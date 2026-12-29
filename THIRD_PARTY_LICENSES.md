# Third-Party Licenses & Attributions

RNAnvil's own C++17 solver code, Python orchestration scripts, and web interface are released under the **MIT License** (`LICENSE`). Third-party folding engines, parameter files, and upstream solver code carry their own licenses:

## 1. EternaFold (`EternaFoldParams.v1`, `contrafold`)
- **Upstream:** https://github.com/eternagame/EternaFold
- **License:** BSD 3-Clause (`CONTRAfold-SE / EternaFold license`, Stanford University & Chuong Do / CONTRAfold license).
- **Redistribution note:** `engine_src/EternaFoldParams.v1` is bundled here under the BSD 3-Clause terms and embedded into `web/wasm/rnanvil.wasm`.
- **Citation:** Wayment-Steele, H. K., et al. (2022). *RNA secondary structure packages evaluated and improved by high-throughput experiments.* Nature Methods, 19, 1234–1242.
- **Full license text** (BSD 3-Clause requires that binary redistributions reproduce it, so it is included here and in the standalone HTML):

```text
CONTRAfold-SE / EternaFold license
=====================
Copyright (c) 2017, 2020-2022 The Board of Trustees of the Leland Stanford Junior University
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


CONTRAfold license
==================

Copyright (c) 2006, Chuong Do
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

* Redistributions of source code must retain the above copyright
  notice, this list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above
  copyright notice, this list of conditions and the following disclaimer
  in the documentation and/or other materials provided with the
  distribution.

* Neither the name of Stanford University nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## 2. LinearFold / LinearFoldE (`linearfold_e`, `feature_weight_e.h`)
- **Upstream:** https://github.com/LinearFold/LinearFold (commit `05c9803ae700fc528c82e63cec12ec7c9d3b498a`)
- **License:** Free software for research, educational, and commercial use and modification, provided the package and derived works are **not redistributed for any fee** (other than media costs) and proper credit is given. Contact the corresponding author for inclusion in a commercial product.
- **Citation:** Huang, L., Zhang, H., Deng, D., Zhao, K., Liu, K., Hendrix, D., & Mathews, D. (2019). *LinearFold: linear-time approximate RNA folding by 5'-to-3' dynamic programming and beam search.* Bioinformatics, 35(14), i295–i304.

## 3. ViennaRNA Package (`1.8.5` + EternaJS ligand patch, `2.1.9`, `2.4.9`)
- **Upstream:** https://www.tbi.univie.ac.at/RNA/
- **License:** Free software for research, educational, and commercial use and modification, provided the package and derived works are **not redistributed for any fee** (other than media costs) and proper credit is given to the authors and the Institute for Theoretical Chemistry of the University of Vienna. Contact the authors for inclusion in a commercial product.
- **Credit, as the license requires:** ViennaRNA is the work of its authors at the **Institute for Theoretical Chemistry, University of Vienna**. The versions used here are **1.8.5** (patched, see below), **2.1.9** (native plain Vienna2) and **2.4.9** (native site/partition-function paths, and both Vienna2 paths in the WebAssembly build).
- **Redistribution note:** Native ViennaRNA binaries are **not** committed here; `scripts/install_engines.sh` builds them locally from upstream source tarballs. If publishing `web/wasm/rnanvil.wasm` or `web/wasm/rnanvil_v2.wasm`, verify your intended use complies with ViennaRNA's non-fee license. Note that `--permissive-only` omits ViennaRNA but **still builds LinearFoldE**, which carries its own non-fee terms (§ 2) — it is not a "no third-party terms" switch.
- **The Eterna aptamer/ligand patch.** `engine_src/vienna1-eterna.patch` is a patch **against ViennaRNA 1.8.5** that adds the small-molecule binding-site bonus (`cofold_with_binding_site`, `-4.86 kcal/mol`). It is a derivative of ViennaRNA and is governed by the ViennaRNA terms above. It originates with **Eterna / the Das Lab at Stanford University**, who authorize its inclusion and redistribution here.

  A note for anyone tracing provenance: an identical copy of this patch is vendored in the [EternaJS](https://github.com/eternagame/EternaJS) repository at `lib/Vienna1/`, and EternaJS carries no per-directory license file, so its repository-root LICENSE (which covers the EternaJS client, copyright 2020) can appear to apply. It does not govern this patch, which is ViennaRNA-derived C code predating that copyright. Same rightsholder either way; recorded here so a provenance check does not reach the wrong conclusion.
- **Citation:** Lorenz, R., et al. (2011). *ViennaRNA Package 2.0.* Algorithms for Molecular Biology, 6(1), 26.

## 4. NUPACK 3.0.6 (Optional, CLI only)
- **Upstream:** https://www.nupack.org/
- **License:** Separate license from California Institute of Technology. NUPACK source, parameters and binaries are **not** included in this repository or its WebAssembly build — only wrapper and search code that calls a NUPACK you install yourself. Note that the NUPACK 3.0 User Guide (§ 1.7) *does* permit redistribution for non-commercial academic purposes under conditions; we have not obtained or reviewed the exact 3.0.6 agreement, so we make no claim either way and simply do not ship it. Anyone wanting NUPACK inside a public build should get the applicable agreement first.
- **Citation:** Zadeh, J. N., et al. (2011). *NUPACK: Analysis and design of nucleic acid systems.* Journal of Computational Chemistry, 32(1), 170–173.

## 5. Autokit / `inv_rna` (Amit Kohli et al.)

- **Upstream:** https://github.com/apsk14/autokit
- **License:** MIT, Copyright (c) 2026 Amit Kohli (full text below).
- **What RNAnvil uses it for:** the Autokit `inv_rna` kit is five auto-evolved single-state solvers (`solver_a` .. `solver_e`) judged against ViennaRNA 1.8.5. RNAnvil uses it in two distinct ways:
  - **As a derivative work.** As of RNAnvil v1.3, **all five `inv_rna` solvers have been ported to C++17**. All of the files below are covered by the MIT notice reproduced at the end of this section. The three dedicated `solver_inv_*` headers additionally carry the full notice inline at the top of the file; `src/solver_single_omni.hpp` does not, and relies on this notice instead.

    | RNAnvil source | Autokit solver(s) ported | Autokit original |
    |---|---|---|
    | `src/solver_inv_ab.hpp` | `solver_a` (loop-factor CEGAR), `solver_b` (linkage pyramid / BFS) | `solver_a.py`, `solver_b.py` |
    | `src/solver_inv_c.hpp` | `solver_c` (full warm-start form) | `solver_c_warm.py` |
    | `src/solver_inv_de.hpp` | `solver_d` (reversible exact stability domains), `solver_e` (Chow-Liu linkage learning) | `solver_d_warm.py`, `solver_e.py` |
    | `src/solver_single_omni.hpp` | `solver_c` (elite population + phenotype-guided subtree crossover), `solver_d` (topology-first quota restitution) — the earlier, reduced escalations | `solver_c_warm.py`, `solver_d_warm.py` |

    Their Python originals in this repository, `omni_plugins/solver_c_warm.py` and `omni_plugins/solver_d_warm.py`, are likewise ports and are covered by the same notice.
  - **As an external dependency, unmodified.** This path is no longer required for any solver — the ports above cover `solver_a` .. `solver_e` — but it remains available for running Amit Kohli's own code directly. `omni_plugins/run_inv_vienna2.py`, `run_inv_nupack.py`, `run_inv_nupack_p4.py`, `run_inv_efold.py`, `run_inv_lfe.py` and `run_inv_aptamer.py` are drop-in child-process runners that execute an installed Autokit checkout with no on-disk edits (they monkeypatch `core._vienna` inside an isolated child process only). Autokit itself is **not** bundled in this repository; point `RNANVIL_*` paths at your own clone.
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
