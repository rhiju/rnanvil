// In-process wrapper for LinearFoldE (BeamCKYParser, beam=100, sharp turns off, EternaFold weights).
// Compiled alongside LinearFold sources (with engine_src/feature_weight_e.h copied to src/Utils/feature_weight.h).
#include <algorithm>
#include <cctype>
#include <cstring>
#include <string>

// Rename LinearFold's unused Vienna-named global tables so they never collide with linked ViennaRNA 1.8.5.
#define bulge37 lfe_bulge37
#define dangle3_37 lfe_dangle3_37
#define dangle5_37 lfe_dangle5_37
#define hairpin37 lfe_hairpin37
#define Hexaloop37 lfe_Hexaloop37
#define Hexaloops lfe_Hexaloops
#define int11_37 lfe_int11_37
#define int21_37 lfe_int21_37
#define int22_37 lfe_int22_37
#define internal_loop37 lfe_internal_loop37
#define lxc37 lfe_lxc37
#define MAX_NINIO lfe_MAX_NINIO
#define mismatch1nI37 lfe_mismatch1nI37
#define mismatch23I37 lfe_mismatch23I37
#define mismatchExt37 lfe_mismatchExt37
#define mismatchH37 lfe_mismatchH37
#define mismatchI37 lfe_mismatchI37
#define mismatchM37 lfe_mismatchM37
#define ML_BASE37 lfe_ML_BASE37
#define ML_closing37 lfe_ML_closing37
#define ML_intern37 lfe_ML_intern37
#define ninio37 lfe_ninio37
#define stack37 lfe_stack37
#define TerminalAU37 lfe_TerminalAU37
#define Tetraloop37 lfe_Tetraloop37
#define Tetraloops lfe_Tetraloops
#define Triloop37 lfe_Triloop37
#define Triloops lfe_Triloops

#define main linearfold_e_cli_main
#include "LinearFold.cpp"
#undef main

extern "C" int rnanvil_lfe_fold_inproc(const char* seq_c, char* out_struct, double* out_score) {
    if (!seq_c || !out_struct) return 1;
    std::string seq(seq_c);
    if (seq.empty()) {
        out_struct[0] = '\0';
        if (out_score) *out_score = 0.0;
        return 0;
    }
    for (char& c : seq) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (c == 'T') c = 'U';
    }
    // Match stock linearfold_e defaults: beamsize=100, no_sharp_turn=true (!sharpturn), is_verbose=false
    BeamCKYParser parser(100, true, false);
    BeamCKYParser::DecoderResult result = parser.parse(seq, NULL);
    if (result.structure.size() != seq.size()) return 2;
    std::memcpy(out_struct, result.structure.data(), seq.size());
    out_struct[seq.size()] = '\0';
    if (out_score) *out_score = result.score;
    return 0;
}
