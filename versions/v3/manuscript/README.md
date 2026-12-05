# The rank-nine Ferrers question of Jin, Ning, Xu and Duan: two families at all distances

Build with `tectonic note.tex` (Tectonic 0.17.0), or run `pdflatex note.tex` twice with a LaTeX installation providing the packages listed in `note.tex`.

The written proof in Theorem 1 gives nested optimal codes at all distances for the two stated families, and the additional block-size-one case. Corollary 2 specializes the construction to `[[2,3,4,4]]_e` and the rank-nine question over every finite field. The Lean declaration [`problem1_rank_nine`](https://github.com/the-omega-institute/trureturing/blob/ca74b0147c8f6d0262f5ebc31b73b593a858eb4c/D5/S3/Combinatorics/SubspaceCodes/FerrersRankNine.lean#L479) establishes existence, exact distance and optimality for block size three and distance nine when the field has odd order greater than three.

Run `python3 verify.py` and `python3 verify_families.py` in that order to reproduce `checker.txt`. The first script computes binary generator support, dimensions and rank witnesses for the original height pattern at block sizes 1–3 and every distance, and computes the minimum rank exhaustively at block size 1. The second solves the binary support equations directly and checks full prefix projection and minimum-rank witnesses at every distance for the three listed examples. The written argument gives the universal rank lower bound.

License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
