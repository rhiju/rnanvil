#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>
#if !defined(__EMSCRIPTEN__)
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#elif defined(RNANVIL_WASM_LFE)
extern "C" int rnanvil_lfe_fold_inproc(const char* seq, char* out_struct, double* out_score);
#endif

namespace rnanvil {

// Persistent subprocess pipe driver for LinearFoldE (native) or in-process BeamCKYParser (WASM)
class LinearFoldEEngine {
public:
    std::string bin_path;
    bool available = false;
    std::mutex mu;

    bool init(const std::string& path) {
#if defined(RNANVIL_WASM_LFE)
        (void)path;
        available = true;
        return true;
#elif defined(__EMSCRIPTEN__)
        (void)path;
        available = false;
        return false;
#else
        bin_path = path;
        available = (!path.empty() && access(path.c_str(), X_OK) == 0);
        return available;
#endif
    }

    bool fold(const std::string& seq, std::string& out_struct, double& out_score) const {
#if defined(RNANVIL_WASM_LFE)
        std::vector<char> buf(seq.size() + 16, 0);
        double sc = 0.0;
        int rc = rnanvil_lfe_fold_inproc(seq.c_str(), buf.data(), &sc);
        if (rc != 0) return false;
        out_struct.assign(buf.data(), seq.size());
        out_score = sc;
        return true;
#elif defined(__EMSCRIPTEN__)
        (void)seq; (void)out_struct; (void)out_score;
        return false;
#else
        if (!available) return false;
        int in_fd[2], out_fd[2];
        if (pipe(in_fd) != 0 || pipe(out_fd) != 0) return false;
        pid_t pid = fork();
        if (pid < 0) {
            close(in_fd[0]); close(in_fd[1]);
            close(out_fd[0]); close(out_fd[1]);
            return false;
        }
        if (pid == 0) {
            dup2(in_fd[0], STDIN_FILENO);
            dup2(out_fd[1], STDOUT_FILENO);
            int devnull = open("/dev/null", 1);
            if (devnull >= 0) { dup2(devnull, STDERR_FILENO); close(devnull); }
            close(in_fd[0]); close(in_fd[1]);
            close(out_fd[0]); close(out_fd[1]);
            execl(bin_path.c_str(), bin_path.c_str(), nullptr);
            _exit(127);
        }
        close(in_fd[0]);
        close(out_fd[1]);
        std::string payload = seq + "\n";
        ssize_t off = 0;
        while (off < static_cast<ssize_t>(payload.size())) {
            ssize_t w = write(in_fd[1], payload.data() + off, payload.size() - off);
            if (w <= 0) break;
            off += w;
        }
        close(in_fd[1]);
        std::string stdout_s;
        char buf[4096];
        ssize_t r;
        while ((r = read(out_fd[0], buf, sizeof(buf))) > 0) stdout_s.append(buf, r);
        close(out_fd[0]);
        int st = 0;
        waitpid(pid, &st, 0);

        // Parse line matching "^([.()]+) (-?[\d.]+)"
        size_t pos = 0;
        while (pos < stdout_s.size()) {
            size_t nl = stdout_s.find('\n', pos);
            std::string ln = (nl == std::string::npos) ? stdout_s.substr(pos) : stdout_s.substr(pos, nl - pos);
            pos = (nl == std::string::npos) ? stdout_s.size() : nl + 1;
            if (ln.size() > seq.size() + 2 && ln[seq.size()] == ' ' && ln[seq.size() + 1] == '(') {
                bool ok = true;
                for (size_t i = 0; i < seq.size(); ++i) {
                    if (ln[i] != '.' && ln[i] != '(' && ln[i] != ')') { ok = false; break; }
                }
                if (ok) {
                    out_struct = ln.substr(0, seq.size());
                    size_t rp = ln.find(')', seq.size() + 2);
                    if (rp != std::string::npos) {
                        out_score = std::stod(ln.substr(seq.size() + 2, rp - (seq.size() + 2)));
                    } else {
                        out_score = 0.0;
                    }
                    return true;
                }
            }
        }
        return false;
#endif
    }
};

}  // namespace rnanvil
