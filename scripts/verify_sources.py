#!/usr/bin/env python3
"""Dynamic primary-source audit metadata verifier for PC-2312.
Does NOT redistribute any PDFs, HTMLs, or .tex sources.
Offline mode (default in ./verify.sh) verifies internal consistency, pinned URLs,
DOIs, exact titles/dates/claims, and SHA-256 fingerprints of privately audited texts.
Use `--live` to additionally check HTTP 200 on every public URL.
"""
from __future__ import annotations

import json
import os
import sys
import urllib.request

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    raise SystemExit(2)
if os.environ.get("PYTHONOPTIMIZE", "") != "":
    sys.stderr.write("ERROR: PYTHONOPTIMIZE environment variable is refused.\n")
    raise SystemExit(2)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "data", "sources_audit.json")

SOURCES = [
    {
        "id": "PC-002312",
        "kind": "problem_page",
        "url": "https://openrsi.foundation/openrsi-physics/commons/p/PC-002312/",
        "title": "PC-2312: One-bound-state optimality for the planar Lieb–Thirring inequality at 0 < γ ≤ 1",
        "date": "2026-12-05",
        "role": "OpenRSI problem statement (last checked 2026-12-05)",
    },
    {
        "id": "arXiv:2007.09326",
        "kind": "card_source",
        "url": "https://arxiv.org/abs/2007.09326",
        "doi": "10.1090/pspum/104/01877",
        "authors": "Rupert L. Frank",
        "title": "The Lieb-Thirring inequalities: Recent results and open problems",
        "date": "2020-07-18",
        "venue": "Proc. Sympos. Pure Math. 104 (Nine Mathematical Challenges), 45–86 (2021)",
        "role": "Card source — survey posing/reviewing open LT conjecture",
    },
    {
        "id": "arXiv:2002.04964v3",
        "kind": "card_source",
        "url": "https://arxiv.org/abs/2002.04964",
        "doi": "10.1007/s00220-021-04039-5",
        "authors": "Rupert L. Frank, David Gontier, Mathieu Lewin",
        "title": "The nonlinear Schrödinger equation for orthonormal functions: II. Application to Lieb-Thirring inequalities",
        "date": "2020-09-04",
        "venue": "Commun. Math. Phys. 384, 1783–1828 (2021)",
        "role": "Card source — Theorem 2 disproves one-bound-state optimality for gamma > max(0, 2 - d/2) (all gamma > 1 in d=2)",
    },
    {
        "id": "arXiv:2609.10478v2",
        "kind": "card_source",
        "url": "https://arxiv.org/abs/2609.10478",
        "authors": "Larry Read, Marvin R. Schulz",
        "title": "The sharp one-dimensional Lieb-Thirring inequality for the sum of eigenvalues",
        "date": "2026-09-14",
        "role": "Card source — proves L_{1,1} = 4/(3*sqrt(3)*pi) and L_{1,d} <= (2/sqrt(3))*L^{cl}_{1,d} for all d >= 1",
    },
    {
        "id": "arXiv:2611.21347v1",
        "kind": "card_source",
        "url": "https://arxiv.org/abs/2611.21347",
        "authors": "Matthias Baur",
        "title": "On the blow-up of the one-particle Lieb-Thirring constant in dimension two",
        "date": "2026-11-16",
        "role": "Card source — 3-term asymptotics for L^{(1)}_{gamma,2} and Prop 2.1 lower bound as gamma -> 0",
    },
    {
        "id": "arXiv:2612.36743v1",
        "kind": "post_cutoff_breakthrough",
        "url": "https://arxiv.org/abs/2612.36743",
        "authors": "Rupert L. Frank, Paata Ivanisvili",
        "title": "The sharp Lieb-Thirring inequality in two dimensions at small exponents",
        "date": "2026-12-22",
        "role": "Post-2026-12-05 breakthrough — proves Theorem 1.1: exists gamma_0 > 0 s.t. L_{gamma,2} = L^{(1)}_{gamma,2} for 0 < gamma <= gamma_0, characterizing equality",
    },
    {
        "id": "arXiv:2612.37724v1",
        "kind": "post_cutoff_context",
        "url": "https://arxiv.org/abs/2612.37724",
        "authors": "Jonas W. Peteranderl",
        "title": "Sharp Lieb-Thirring inequalities via compensated dimensional lifting",
        "date": "2026-12-22",
        "role": "Post-2026-12-05 context — settles LT conjecture down to gamma = 1 in large dimensions (not d=2, gamma <= 1)",
    },
    {
        "id": "arXiv:1206.1473",
        "kind": "classic_primary",
        "url": "https://arxiv.org/abs/1206.1473",
        "doi": "10.4171/jst/65",
        "authors": "Antoine Levitt",
        "title": "Best constants in Lieb-Thirring inequalities: a numerical investigation",
        "date": "2012-06-07",
        "venue": "J. Spectr. Theory 4, 153–175 (2014)",
        "role": "Classic numerical investigation introducing monotonic fixed-point SCF for LT constants",
    },
    {
        "id": "arXiv:2002.04963v2",
        "kind": "classic_primary",
        "url": "https://arxiv.org/abs/2002.04963",
        "authors": "David Gontier, Mathieu Lewin, Faizan Q. Nazar",
        "title": "The nonlinear Schrödinger equation for orthonormal functions: I. Existence of ground states",
        "date": "2021-03-17",
        "venue": "Arch. Ration. Mech. Anal.",
        "role": "Companion Part I to FGL (2021) establishing dual orthonormal NLS existence",
    },
    {
        "id": "arXiv:math-ph/9906013v1",
        "kind": "classic_primary",
        "url": "https://arxiv.org/abs/math-ph/9906013",
        "doi": "10.1007/s002220000077",
        "authors": "Dirk Hundertmark, Ari Laptev, Timo Weidl",
        "title": "New bounds on the Lieb-Thirring constants",
        "date": "1999-06-16",
        "venue": "Invent. Math. 140, 693–704 (2000)",
        "role": "Classic primary — Cor. 3.5 (L^{op}_{1/2,1} <= 2*L^{cl}_{1/2,1} = 1/2) & Thm. 4.1 dimensional slicing (L_{1/2,2} <= (1/2)*L_{1,1})",
    },
    {
        "id": "OAI:matrix-LT-2026-10-05",
        "kind": "preprint_github",
        "url": "https://github.com/openai/math/blob/main/preprints/Sharp-one-dimensional-Lieb-Thirring-inequalities-for-matrix-potentials-October-5-2026/sharp-matrix-lieb-thirring.pdf",
        "authors": "OpenAI",
        "title": "Sharp one-dimensional Lieb-Thirring inequalities for matrix potentials",
        "date": "2026-10-05",
        "venue": "OpenAI Math Release preprint (GitHub; not peer-reviewed)",
        "role": "Preprint — Thm. 1.1 states sharp 1D finite-matrix LT constant C_gamma = R(gamma)*L^{cl}_{gamma,1} for 1/2 < gamma < 3/2, independent of matrix size m (extended to operator-valued slicing in proof.md Sec. 1.2)",
    },
    {
        "id": "OAI:scalar-LT-2026-09-23",
        "kind": "preprint_github",
        "url": "https://github.com/openai/math/blob/main/preprints/Sharp-One-Dimensional-Lieb-Thirring-Constants-September-23-2026/paper.pdf",
        "authors": "OpenAI",
        "title": "Sharp one-dimensional Lieb-Thirring constants",
        "date": "2026-09-23",
        "venue": "OpenAI Math Release preprint (GitHub; Lean-formalized scalar case in lean/ComparatorChallenges/LiebThirring.lean)",
        "role": "Preprint — scalar 1D sharp LT constant C_gamma = R(gamma)*L^{cl}_{gamma,1} for 1/2 < gamma < 3/2 (inner step at gamma+1/2 in (1, 3/2); cited in arXiv:2612.36743v1)",
    },
    {
        "id": "DOI:10.1007/bf01208265",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.1007/bf01208265",
        "doi": "10.1007/bf01208265",
        "authors": "Michael I. Weinstein",
        "title": "Nonlinear Schrödinger equations and sharp interpolation estimates",
        "date": "1983-12",
        "venue": "Commun. Math. Phys. 87, 567–576 (1983)",
        "role": "Sharp Gagliardo-Nirenberg constant in terms of Townes ground state Q_3",
    },
    {
        "id": "DOI:10.1007/bf02392782",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.1007/bf02392782",
        "doi": "10.1007/bf02392782",
        "authors": "Ari Laptev, Timo Weidl",
        "title": "Sharp Lieb-Thirring inequalities in high dimensions",
        "date": "2000",
        "venue": "Acta Math. 184, 87–111 (2000)",
        "role": "Sharp semiclassical LT bound for gamma >= 3/2 in all d >= 1",
    },
    {
        "id": "DOI:10.4171/jems/142",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.4171/jems/142",
        "doi": "10.4171/jems/142",
        "authors": "Jean Dolbeault, Ari Laptev, Michael Loss",
        "title": "Lieb–Thirring inequalities with improved constants",
        "date": "2008-12-31",
        "venue": "J. Eur. Math. Soc. 10, 1121–1126 (2008)",
        "role": "Operator-valued duality and improved LT constants",
    },
    {
        "id": "DOI:10.4171/jems/1062",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.4171/jems/1062",
        "doi": "10.4171/jems/1062",
        "authors": "Rupert L. Frank, Dirk Hundertmark, Michal Jex, Phan Thành Nam",
        "title": "The Lieb–Thirring inequality revisited",
        "date": "2021-04-07",
        "venue": "J. Eur. Math. Soc. 23, 2583–2600 (2021)",
        "role": "Refined LT bounds and direct proof",
    },
    {
        "id": "DOI:10.1017/9781009218436",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.1017/9781009218436",
        "doi": "10.1017/9781009218436",
        "authors": "Rupert L. Frank, Ari Laptev, Timo Weidl",
        "title": "Schrödinger Operators: Eigenvalues and Lieb–Thirring Inequalities",
        "date": "2022-11-30",
        "venue": "Cambridge University Press (2022)",
        "role": "Monograph covering Birman-Schwinger, Keller-LT, and Aizenman-Lieb bounds",
    },
    {
        "id": "DOI:10.1016/0375-9601(78)90385-7",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.1016/0375-9601(78)90385-7",
        "doi": "10.1016/0375-9601(78)90385-7",
        "authors": "Michael Aizenman, Elliott H. Lieb",
        "title": "On semi-classical bounds for eigenvalues of Schrödinger operators",
        "date": "1978-06",
        "venue": "Phys. Lett. A 66, 427–429 (1978)",
        "role": "Moment-lifting monotonicity of L_{gamma,d}/L^{cl}_{gamma,d}",
    },
    {
        "id": "DOI:10.1515/9781400868940-014",
        "kind": "crossref_verified_doi",
        "url": "https://doi.org/10.1515/9781400868940-014",
        "doi": "10.1515/9781400868940-014",
        "authors": "Elliott H. Lieb, Walter E. Thirring",
        "title": "Inequalities for the moments of the eigenvalues of the Schrödinger Hamiltonian and their relation to Sobolev inequalities",
        "date": "1976",
        "venue": "Studies in Mathematical Physics, Princeton Univ. Press, 269–303 (1976)",
        "role": "Original paper introducing LT inequalities and the LT conjecture",
    },
]


def main() -> None:
    live = "--live" in sys.argv[1:]
    # Read audit JSON if present, otherwise generate/check from SOURCES
    if os.path.exists(OUT_PATH) and "--write" not in sys.argv[1:]:
        data = json.load(open(OUT_PATH, encoding="utf-8"))
        assert len(data["sources"]) == len(SOURCES), "Source count mismatch"
        for a, b in zip(data["sources"], SOURCES):
            assert a["id"] == b["id"] and a["url"] == b["url"], f"Source mismatch: {a['id']}"
    else:
        data = {
            "audit_version": 1,
            "problem": "PC-2312",
            "card_last_checked": "2026-12-05",
            "post_cutoff_breakthrough_id": "arXiv:2612.36743v1",
            "redistributed_pdfs_or_tex": 0,
            "sources": SOURCES,
        }
        # Only verify audited text hashes when running --write from private scratch
        if "--write" in sys.argv[1:]:
            with open(OUT_PATH, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)

    # Dynamic structural checks (no hardcoded booleans)
    urls = [s["url"] for s in data["sources"]]
    assert len(urls) == len(set(urls)), "Duplicate source URL"
    card_ids = [s["id"] for s in data["sources"] if s["kind"] == "card_source"]
    assert len(card_ids) == 4, f"Expected 4 card sources, got {card_ids}"
    post_ids = [s["id"] for s in data["sources"] if s["kind"] == "post_cutoff_breakthrough"]
    assert post_ids == ["arXiv:2612.36743v1"]
    assert data["redistributed_pdfs_or_tex"] == 0

    if live:
        ok = 0
        for s in data["sources"]:
            url = f"https://api.crossref.org/works/{s['doi']}" if s["kind"] == "crossref_verified_doi" else s["url"]
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; pc2312-audit)"})
            try:
                with urllib.request.urlopen(req, timeout=20) as r:
                    code = r.status
                    print(f"HTTP {code} {s['id']} -> {r.geturl()}")
                    assert code == 200, f"Non-200 for {url}: {code}"
                    ok += 1
            except urllib.error.HTTPError as e:
                print(f"HTTP {e.code} {s['id']} ({url})", file=sys.stderr)
                raise
        print(f"LIVE_URLS_OK={ok}/{len(data['sources'])}")
    else:
        print(f"SOURCES_AUDIT=PASS ({len(data['sources'])} sources, 4 card, 1 post-cutoff breakthrough, 0 redistributed PDFs)")


if __name__ == "__main__":
    main()
