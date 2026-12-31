#include "Source/Morph.h"
#include <cstdio>
// A = 220 Hz harmonics + noise, B = 311 Hz saw-like. Measures level at each pitch.
int main() {
    const double sr = 48000, tau = 6.283185307;
    for (int mode = 0; mode < mm::NumModes; ++mode) {
        mm::Channel c; std::vector<float> y; unsigned r = 1;
        for (int i = 0; i < 96000; ++i) {
            float a = 0, b = 0; r = r * 1103515245u + 12345u;
            for (int h = 1; h <= 8; ++h) { a += 0.2f / h * std::sin(tau * 220 * h * i / sr); b += 0.2f / h * std::sin(tau * 311 * h * i / sr); }
            a += 0.02f * ((r >> 16) / 32768.0f - 1);
            y.push_back(c.process(a, b, 0.5f, mode, 0.35f));
        }
        auto lvl = [&](double f) { double re = 0, im = 0; for (int i = 48000; i < 96000; ++i) { re += y[i] * std::cos(tau*f*i/sr); im += y[i] * std::sin(tau*f*i/sr); } return 2 * std::hypot(re, im) / 48000; };
        printf("mode %d  B(311)=%.3f  A(220)=%.4f  between(265)=%.4f\n", mode, lvl(311), lvl(220), lvl(265));
    }
}
