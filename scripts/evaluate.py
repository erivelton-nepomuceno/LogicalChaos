#!/usr/bin/env python3
"""Evaluate a LogicalChaos submission (submissions/<id>/system.yaml).

Checks, in order:
  1. schema      - required fields, types, safe equations (whitelisted AST only)
  2. bounded     - fixed-point orbit stays inside the declared range
  3. lyapunov    - largest Lyapunov exponent (float model, Benettin method) > 0
  4. bitflip     - in the n-bit fixed-point model, flipping the LSB of x0
                   grows to O(1) separation (step at which it happens)
  5. gates       - gate-count estimate from the expression tree
                   (adder 5n, n x n multiplier 6n^2, constant multiply via CSD
                   shift-and-add, |x| n XOR, comparison/mux 2n per op)

Writes results/<id>.json and exits non-zero if the submission is rejected.
"""
import ast, json, math, sys, pathlib, random
import yaml

ROOT = pathlib.Path(__file__).resolve().parent.parent
ALLOWED_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Name, ast.Load,
                 ast.Constant, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.USub,
                 ast.UAdd, ast.Call, ast.IfExp, ast.Compare, ast.Lt, ast.Gt,
                 ast.LtE, ast.GtE, ast.Pow)
ALLOWED_FUNCS = {"abs": abs, "min": min, "max": max}
REQUIRED = ["name", "equations"]   # everything else has a default (see normalise)


class Reject(Exception):
    pass


# ---------------------------------------------------------------- schema
import re
FLOW_LHS = [r"^d\s*(\w+)\s*/\s*dt$", r"^(\w+)\s*'$", r"^(\w+)\s*\u0307$", r"^(\w+)_?dot$"]
MAP_LHS = [r"^(\w+)\s*[\[\(]\s*[nk]\s*\+\s*1\s*[\]\)]$", r"^(\w+)_\{?[nk]\+1\}?$", r"^(\w+)\s*\+$", r"^(\w+)\s*next$"]


def parse_equations(text):
    """Turn free text such as 'dx/dt = s*(y-x)' or 'x[n+1] = r*x[n]*(1-x[n])'
    (one per line; lines like 'a = 1.4' are parameters) into (kind, state,
    equations, params)."""
    lines = text if isinstance(text, list) else str(text).replace(";", "\n").splitlines()
    kind, state, eqs, params = None, [], {}, {}
    for line in lines:
        line = str(line).split("#")[0].strip().rstrip(",")
        if not line or "=" not in line:
            continue
        lhs, rhs = (t.strip() for t in line.split("=", 1))
        lhs = lhs.replace("\u2032", "'").replace(" ", "")
        hit = None
        for pat, k in [(q, "flow") for q in FLOW_LHS] + [(q, "map") for q in MAP_LHS]:
            m = re.match(pat, lhs)
            if m:
                hit = (m.group(1), k); break
        if hit is None:
            try:
                params[lhs] = float(eval(rhs.replace("^", "**"), {"__builtins__": {}}, dict(params)))
                continue
            except Exception:
                raise Reject(f"cannot read line '{line}': write dx/dt = ... for a flow, "
                             "x[n+1] = ... for a map, or a = 1.4 for a parameter")
        v, k = hit
        if kind and k != kind:
            raise Reject("mix of differential and difference equations")
        kind = k
        rhs = re.sub(r"(\w+)\s*[\[\(]\s*[nk]\s*[\]\)]", r"\1", rhs)   # x[n], x(n) -> x
        rhs = re.sub(r"(\w+)_\{?[nk]\}?", r"\1", rhs)                       # x_n -> x
        rhs = rhs.replace("^", "**").replace("\u00b7", "*").replace("|", " abs_bar ")
        rhs = re.sub(r"abs_bar(.*?)abs_bar", r"abs(\1)", rhs)
        state.append(v); eqs[v] = rhs
    if not eqs:
        raise Reject("no equations found")
    return kind, state, eqs, params


def normalise(spec):
    """Fill every optional field so that a submission can be just a name and equations."""
    eq = spec["equations"]
    if isinstance(eq, dict):          # detailed form: {x: rhs, ...}
        spec.setdefault("state", list(eq))
        if "kind" not in spec:
            raise Reject("with equations as a mapping, give kind: map or flow (or write dx/dt = ... lines)")
    else:
        kind, state, eqs, params = parse_equations(eq)
        spec["kind"], spec["state"], spec["equations"] = spec.get("kind", kind), state, eqs
        spec["params"] = {**params, **(spec.get("params") or {})}
    spec.setdefault("author", "anonymous")
    spec.setdefault("family", "flow" if spec["kind"] == "flow" else "map")
    spec.setdefault("word_bits", 32)
    if spec["kind"] == "flow":
        spec.setdefault("dt", 2 ** -7)
    spec["_auto"] = [k for k in ("initial", "frac_bits") if k not in spec]
    return spec


def auto_fill(spec, params, trees):
    """Choose an initial condition that stays bounded and the fraction bits that fit it."""
    step = make_step(spec, params, trees)
    m = len(spec["state"])
    tries = [spec["initial"]] if "initial" in spec else \
        [[0.1 + 0.01 * i for i in range(m)], [0.5] * m, [1.0] * m, [-0.3 + 0.2 * i for i in range(m)]]
    for x0 in tries:
        x, peak, ok = [float(v) for v in x0], 0.0, True
        try:
            for _ in range(5000):
                x = step(x)
                peak = max(peak, max(abs(v) for v in x))
                if not math.isfinite(peak) or peak > 1e6:
                    ok = False; break
        except (OverflowError, ZeroDivisionError, ValueError):
            ok = False
        if ok:
            spec["initial"] = [float(v) for v in x0]
            ib = max(1, math.ceil(math.log2(2 * peak + 1))) + 1      # integer bits incl. sign + headroom
            spec.setdefault("frac_bits", int(spec["word_bits"]) - ib - 1)
            spec.setdefault("bound", 2 ** ib)
            return
    raise Reject("could not find an initial condition with a bounded orbit; please give initial: [...]")


def load(path):
    spec = yaml.safe_load(path.read_text())
    if not isinstance(spec, dict):
        raise Reject("system.yaml is not a mapping")
    missing = [k for k in REQUIRED if k not in spec]
    if missing:
        raise Reject(f"missing fields: {missing}")
    spec = normalise(spec)
    if spec["kind"] not in ("map", "flow"):
        raise Reject("kind must be 'map' or 'flow'")
    state = spec["state"]
    if not (isinstance(state, list) and 1 <= len(state) <= 6):
        raise Reject("state must list 1-6 variable names")
    if set(spec["equations"]) != set(state):
        raise Reject("equations must give exactly one update per state variable")
    if "initial" in spec and len(spec["initial"]) != len(state):
        raise Reject("initial must have one value per state variable")
    if spec["kind"] == "flow":
        dt = spec.get("dt")
        if dt is None or dt <= 0:
            raise Reject("flow needs dt > 0")
    params = spec.get("params", {}) or {}
    names = set(state) | set(params)
    trees = {}
    for v, src in spec["equations"].items():
        try:
            tree = ast.parse(str(src), mode="eval")
        except SyntaxError as e:
            raise Reject(f"equation for {v}: {e}")
        for node in ast.walk(tree):
            if not isinstance(node, ALLOWED_NODES):
                raise Reject(f"equation for {v}: '{type(node).__name__}' not allowed")
            if isinstance(node, ast.Call) and (not isinstance(node.func, ast.Name)
                                               or node.func.id not in ALLOWED_FUNCS):
                raise Reject(f"equation for {v}: only abs/min/max calls allowed")
            if isinstance(node, ast.Name) and node.id not in names | set(ALLOWED_FUNCS):
                raise Reject(f"equation for {v}: unknown name '{node.id}'")
            if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)):
                raise Reject(f"equation for {v}: only numeric constants")
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow) and not (
                    isinstance(node.right, ast.Constant) and node.right.value in (2, 3, 4, 5)):
                raise Reject(f"equation for {v}: powers must be x^2 ... x^5")
        trees[v] = tree
    if spec.get("_auto") or "frac_bits" not in spec:
        auto_fill(spec, params, trees)
    n, f = int(spec["word_bits"]), int(spec["frac_bits"])
    if not (8 <= n <= 64 and 0 < f < n):
        raise Reject("need 8 <= word_bits <= 64 and 0 < frac_bits < word_bits")
    return spec, params, trees


# ---------------------------------------------------------------- models
def make_step(spec, params, trees):
    code = {v: compile(t, v, "eval") for v, t in trees.items()}
    state, kind, dt = spec["state"], spec["kind"], spec.get("dt", 1.0)

    def step(x):
        env = dict(params); env.update(zip(state, x)); env.update(ALLOWED_FUNCS)
        rhs = [eval(code[v], {"__builtins__": {}}, env) for v in state]
        if kind == "map":
            return rhs
        return [xi + dt * r for xi, r in zip(x, rhs)]
    return step


def quantise(x, f, n):
    """Round to f fractional bits and wrap to n-bit two's complement."""
    q = [int(round(v * (1 << f))) for v in x]
    lim = 1 << (n - 1)
    q = [((v + lim) % (1 << n)) - lim for v in q]
    return q


def fixed_orbit(step, x0, f, n, steps):
    """Fixed-point model: quantise after every step (bit-exact to the gates up
    to the rounding of internal products)."""
    q = quantise(x0, f, n)
    out = []
    for _ in range(steps):
        x = [v / (1 << f) for v in q]
        q = quantise(step(x), f, n)
        out.append(q)
    return out


def lyapunov(step, x0, steps=20000, d0=1e-9, warm=1000):
    x = list(x0)
    for _ in range(warm):
        x = step(x)
    y = [x[0] + d0] + x[1:]
    s = 0.0
    for _ in range(steps):
        x, y = step(x), step(y)
        d = math.sqrt(sum((a - b) ** 2 for a, b in zip(x, y)))
        if not math.isfinite(d) or d == 0:
            return float("nan")
        s += math.log(d / d0)
        y = [a + (b - a) * d0 / d for a, b in zip(x, y)]
    return s / steps


# ---------------------------------------------------------------- gates
def csd_digits(c, f):
    v, k = abs(int(round(c * (1 << f)))), 0
    while v:
        if v & 1:
            v -= 2 - (v & 3); k += 1
        v >>= 1
    return k


def is_const(node, params):
    if isinstance(node, ast.Constant):
        return True
    if isinstance(node, ast.Name) and node.id in params:
        return True
    if isinstance(node, ast.UnaryOp):
        return is_const(node.operand, params)
    if isinstance(node, ast.BinOp):
        return is_const(node.left, params) and is_const(node.right, params)
    return False


def const_val(node, params):
    return eval(compile(ast.Expression(node), "c", "eval"), {"__builtins__": {}}, dict(params))


def gates(node, params, n, f):
    """Return (gates, multipliers) for an expression tree."""
    if isinstance(node, ast.Expression):
        return gates(node.body, params, n, f)
    if is_const(node, params) or isinstance(node, ast.Name):
        return 0, 0
    if isinstance(node, ast.UnaryOp):
        g, m = gates(node.operand, params, n, f)
        return g + (n if isinstance(node.op, ast.USub) else 0), m
    if isinstance(node, ast.Call):
        gs = [gates(a, params, n, f) for a in node.args]
        g, m = sum(x[0] for x in gs), sum(x[1] for x in gs)
        extra = n if node.func.id == "abs" else 7 * n * (len(node.args) - 1)
        return g + extra, m
    if isinstance(node, ast.IfExp):
        parts = [gates(x, params, n, f) for x in (node.test, node.body, node.orelse)]
        return sum(p[0] for p in parts) + 2 * n, sum(p[1] for p in parts)
    if isinstance(node, ast.Compare):
        parts = [gates(x, params, n, f) for x in [node.left] + node.comparators]
        return sum(p[0] for p in parts) + 5 * n * len(node.ops), sum(p[1] for p in parts)
    if isinstance(node, ast.BinOp):
        gl, ml = gates(node.left, params, n, f)
        gr, mr = gates(node.right, params, n, f)
        g, m = gl + gr, ml + mr
        if isinstance(node.op, (ast.Add, ast.Sub)):
            return g + 5 * n, m
        if isinstance(node.op, ast.Mult):
            for a in (node.left, node.right):
                if is_const(a, params):
                    k = csd_digits(const_val(a, params), f)
                    return g + 5 * n * max(k - 1, 0), m
            return g + 6 * n * n, m + 1
        if isinstance(node.op, ast.Pow):
            return gl + 6 * n * n * (node.right.value - 1), ml + node.right.value - 1
        if isinstance(node.op, ast.Div):
            if is_const(node.right, params):
                c = const_val(node.right, params)
                k = csd_digits(1 / c, f) if c else 99
                return g + 5 * n * max(k - 1, 0), m
            raise Reject("division by a state variable is not supported")
    raise Reject(f"cannot cost node {type(node).__name__}")


# ---------------------------------------------------------------- main
def evaluate(sub_dir):
    sub_dir = pathlib.Path(sub_dir)
    sid = sub_dir.name
    res = {"id": sid, "status": "rejected", "checks": {}}
    try:
        spec, params, trees = load(sub_dir / "system.yaml")
        res.update({k: spec.get(k) for k in ("name", "author", "kind", "state",
                    "equations", "params", "initial", "word_bits", "frac_bits",
                    "dt", "reference", "description", "fpga", "family", "_auto")})
        res["auto_settings"] = res.pop("_auto") or []
        res["checks"]["schema"] = True
        n, f = int(spec["word_bits"]), int(spec["frac_bits"])
        step = make_step(spec, params, trees)
        x0 = [float(v) for v in spec["initial"]]
        steps = int(spec.get("test_steps", 20000))
        bound = float(spec.get("bound", 2 ** (n - f - 1) * 0.9))

        # bounded (float and fixed)
        x = list(x0); ok = True
        for _ in range(steps):
            x = step(x)
            if not all(math.isfinite(v) and abs(v) < bound for v in x):
                ok = False; break
        res["checks"]["bounded"] = ok
        if not ok:
            raise Reject("float orbit leaves the declared bound")

        lam = lyapunov(step, x0, steps=min(steps, 20000))
        if spec["kind"] == "flow":
            lam = lam / spec["dt"]
        res["lyapunov"] = None if math.isnan(lam) else round(lam, 4)
        res["checks"]["lyapunov_positive"] = bool(lam > 1e-3)

        # bit-flip divergence in the fixed-point model
        a = fixed_orbit(step, x0, f, n, steps)
        thresh = 0.1 * (1 << f)
        flip = flip_bit = None
        for bit in range(0, f // 2 + 1):      # LSB first; rounding may absorb it
            x1 = list(x0); x1[0] += (1 << bit) / (1 << f)
            b = fixed_orbit(step, x1, f, n, steps)
            flip = next((i + 1 for i, (p, q) in enumerate(zip(a, b))
                         if max(abs(u - v) for u, v in zip(p, q)) > thresh), None)
            if flip is not None:
                flip_bit = bit; break
        res["bitflip_step"] = flip
        res["bitflip_bit"] = flip_bit
        res["checks"]["bitflip_diverges"] = flip is not None
        res["checks"]["fixed_bounded"] = all(abs(v) < bound * (1 << f) for s in a for v in s)

        g = m = 0
        for v in spec["state"]:
            gi, mi = gates(trees[v], params, n, f)
            if spec["kind"] == "flow":   # x + dt*rhs: one constant multiply + one adder
                gi += 5 * n * (1 + max(csd_digits(spec["dt"], f) - 1, 0))
            g, m = g + gi, m + mi
        res["gates_est"] = g
        res["multipliers"] = m
        res["state_bits"] = n * len(spec["state"])
        res["gates_per_bit"] = round(g / res["state_bits"], 2)

        passed = all(res["checks"].values())
        res["status"] = "passed" if passed else "rejected"
        if not passed:
            res["reason"] = "failed: " + ", ".join(k for k, v in res["checks"].items() if not v)
    except Reject as e:
        res["reason"] = str(e)
    except Exception as e:  # numerical blow-up etc.
        res["reason"] = f"{type(e).__name__}: {e}"
    return res


def main(argv):
    targets = argv or [str(p) for p in sorted((ROOT / "submissions").iterdir()) if p.is_dir()]
    out = ROOT / "results"; out.mkdir(exist_ok=True)
    bad = 0
    for t in targets:
        r = evaluate(t)
        (out / f"{r['id']}.json").write_text(json.dumps(r, indent=2))
        mark = "PASS" if r["status"] == "passed" else "FAIL"
        print(f"{mark} {r['id']:<20} gates={r.get('gates_est')} lambda={r.get('lyapunov')} "
              f"flip={r.get('bitflip_step')} {r.get('reason','')}")
        bad += r["status"] != "passed"
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
