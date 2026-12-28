# Resolution of Badziahin's Question on Thue-Morse Words in the p-Adic Littlewood Problem

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 2026-12-28
**Format:** Standard `amsart` (8 pages, 3-pass pdfLaTeX, 0 warnings, 0 overfull hboxes)

## Summary

8-page standard amsart paper resolving Badziahin's open 2014/2017 question on Thue-Morse words in LMad for every prime p and all noncommuting positive continued-fraction digit blocks U, V (UV != VU), ruling out arbitrarily long coded Thue-Morse factors inside any putative counterexample to the homogeneous p-adic Littlewood conjecture.

---

## Reproducible Verification

```bash
cd replay
sha256sum -c SHA256SUMS
python3 check.py > new.txt && diff -u checks.txt new.txt
```

---

## AI-Assistance Disclosure

Proof exploration, manuscript drafting, multi-role internal mathematical auditing, verification scripting, and LaTeX typesetting were conducted with AI assistance (OpenAI Astra 6.3). All theorems and proofs in this paper are unconditional and do not rely on numerical or symbolic computation; the accompanying verification archive is provided solely as an independent sanity check on finite identities and instances. Independent human peer review and formal historical priority remain unestablished.

---

## Release SHA-256 Digests

* `paper/Resolution_of_Badziahins_Question_on_Thue_Morse_Words.pdf`: `98aff6c5cacea43673e5d6822ee9b735f1317e25c3cbe535e1dda3dffbf9702e`
* `paper/Resolution_of_Badziahins_Question_on_Thue_Morse_Words.tex`: `d1b6f135a794f86b50a7b30ed597ec93584c3e036539ea4ec3d6c37229806ec0`
* `hexagon/Hexagon_ThueMorse_pAdic_Littlewood_Source.zip`: `22c6922d3db564555eef3e355a7f73b0e85eb46a561a0de06e82a3666516f40d`
* `archive/ThueMorse_pAdic_Littlewood_Replay.zip`: `7347b20550c5a0257f2c420640f7bca3ecec15fe0af82ff59b858646b68ccf04`
