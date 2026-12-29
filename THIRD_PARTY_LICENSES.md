# Third-Party Licenses & Attributions

RNAnvil's own C++17 solver code, Python orchestration scripts, and web interface are released under the **MIT License** (`LICENSE`). Third-party folding engines, parameter files, and upstream solver code carry their own licenses:

## 1. EternaFold (`EternaFoldParams.v1`, `contrafold`)
- **Upstream:** https://github.com/eternagame/EternaFold
- **License:** BSD 3-Clause (`CONTRAfold-SE / EternaFold license`, Stanford University & Chuong Do / CONTRAfold license).
- **Redistribution note:** `engine_src/EternaFoldParams.v1` is bundled here under the BSD 3-Clause terms and embedded into `web/wasm/rnanvil.wasm`.
- **Citation:** Wayment-Steele, H. K., et al. (2022). *RNA secondary structure packages evaluated and improved by high-throughput experiments.* Nature Methods, 19, 1234–1242.

## 2. LinearFold / LinearFoldE (`linearfold_e`, `feature_weight_e.h`)
- **Upstream:** https://github.com/LinearFold/LinearFold (commit `05c9803ae700fc528c82e63cec12ec7c9d3b498a`)
- **License:** Free software for research, educational, and commercial use and modification, provided the package and derived works are **not redistributed for any fee** (other than media costs) and proper credit is given. Contact the corresponding author for inclusion in a commercial product.
- **Citation:** Huang, L., Zhang, H., Deng, D., Zhao, K., Liu, K., Hendrix, D., & Mathews, D. (2019). *LinearFold: linear-time approximate RNA folding by 5'-to-3' dynamic programming and beam search.* Bioinformatics, 35(14), i295–i304.

## 3. ViennaRNA Package (`1.8.5` + EternaJS ligand patch, `2.1.9`, `2.4.18`)
- **Upstream:** https://www.tbi.univie.ac.at/RNA/
- **License:** Free software for research, educational, and commercial use and modification, provided the package and derived works are **not redistributed for any fee** (other than media costs) and proper credit is given to the authors and the Institute for Theoretical Chemistry of the University of Vienna. Contact the authors for inclusion in a commercial product.
- **Redistribution note:** Native ViennaRNA binaries are **not** committed here; `scripts/install_engines.sh` builds them locally from upstream source tarballs and applies `engine_src/vienna1-eterna.patch` (from EternaJS). If publishing `web/wasm/rnanvil.wasm` or `web/wasm/rnanvil_v2.wasm` publicly for free research/educational use, verify your intended use complies with ViennaRNA's non-fee license; otherwise pass `--permissive-only` to `web/build_wasm.sh`.
- **Citation:** Lorenz, R., et al. (2011). *ViennaRNA Package 2.0.* Algorithms for Molecular Biology, 6(1), 26.

## 4. NUPACK 3.0.6 (Optional, CLI only)
- **Upstream:** https://www.nupack.org/
- **License:** Separate academic/non-commercial license from California Institute of Technology. NUPACK source and binaries are **not** included in this repository or its WebAssembly build.
- **Citation:** Zadeh, J. N., et al. (2011). *NUPACK: Analysis and design of nucleic acid systems.* Journal of Computational Chemistry, 32(1), 170–173.

## 5. Autokit / `inv_rna` (Amit Kohli et al.)

- **Upstream:** https://github.com/apsk14/autokit
- **License:** MIT, Copyright (c) 2026 Amit Kohli (full text below).
- **What RNAnvil uses it for:** the Autokit `inv_rna` kit is five auto-evolved single-state solvers (`solver_a` .. `solver_e`) judged against ViennaRNA 1.8.5. RNAnvil uses it in two distinct ways:
  - **As a derivative work.** The single-state escalations in `src/solver_single_omni.hpp` (`solver_c` elite population + phenotype-guided subtree crossover; `solver_d` topology-first quota restitution) and their Python originals `omni_plugins/solver_c_warm.py` and `omni_plugins/solver_d_warm.py` are ports of the corresponding `inv_rna` solvers. These are covered by the MIT notice below.
  - **As an external dependency, unmodified.** `omni_plugins/run_inv_vienna2.py`, `run_inv_nupack.py`, `run_inv_nupack_p4.py`, `run_inv_efold.py`, `run_inv_lfe.py` and `run_inv_aptamer.py` are drop-in child-process runners that execute an installed Autokit checkout with no on-disk edits (they monkeypatch `core._vienna` inside an isolated child process only). Autokit itself is **not** bundled in this repository; point `RNANVIL_*` paths at your own clone.
- **Citation:** Kohli, A., Dave, I., Sodhi, P., Agrawal, L. A., Sankhe, S., Elmaaroufi, K., Fu, M.-m., & Zaharia, M. (2026). *Auto-evolved Kits for Nucleic Acid Design.* arXiv:2612.13014.

```text
MIT License

Copyright (c) 2026 Amit Kohli

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
