# LogicalChaos — open benchmark of chaotic systems as gate networks

Community-submitted chaotic maps and flows, each evaluated automatically and approved by a maintainer,
ranked by the gates needed per state bit. The leaderboard is published with GitHub Pages from `docs/`.

- **Dashboard:** https://erivelton-nepomuceno.github.io/LogicalChaos/
- **Submit a system:** see [CONTRIBUTING.md](CONTRIBUTING.md)

```
submissions/<id>/system.yaml   contributed systems
scripts/evaluate.py            automatic checks -> results/<id>.json
scripts/build_site.py          passed results -> docs/data/systems.json
docs/index.html                dashboard
.github/workflows/             evaluate on PR, publish on merge
```

## One-time setup (maintainer)
1. Push this folder to `github.com/erivelton-nepomuceno/LogicalChaos`.
2. *Settings → Pages → Source:* **GitHub Actions**.
3. *Settings → Branches → main:* require a pull request, 1 approval and **review from Code Owners**.
4. *Settings → Actions → General:* "Require approval for all outside collaborators" for fork PRs.
5. Create labels `evaluation-passed`, `evaluation-failed`, `proposal`.
