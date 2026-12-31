#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace mm {
constexpr int N = 2048, H = 512, B = N / 2 + 1;
constexpr float PI = 3.14159265358979f;
using cf = std::complex<float>;
using Vec = std::vector<float>;
enum Mode { Orbit, Transport, Partials, Formant, DNA, Contagion, Melt, NumModes };

inline void fft(std::vector<cf>& a, bool inv) {
    const int n = (int) a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        const cf w = std::polar(1.0f, (inv ? 2.0f : -2.0f) * PI / len);
        for (int i = 0; i < n; i += len) {
            cf p = 1;
            for (int k = 0; k < len / 2; ++k, p *= w) {
                const cf u = a[i + k], v = a[i + k + len / 2] * p;
                a[i + k] = u + v; a[i + k + len / 2] = u - v;
            }
        }
    }
    if (inv) for (auto& x : a) x /= (float) n;
}

inline float lerp(float a, float b, float t) { return a + (b - a) * t; }
inline float geo(float a, float b, float t) { return std::exp(lerp(std::log(a + 1e-7f), std::log(b + 1e-7f), t)); }
inline float smooth(float x) { x = std::clamp(x, 0.0f, 1.0f); return x * x * (3 - 2 * x); }
inline float at(const Vec& v, float k) {
    k = std::clamp(k, 0.0f, B - 1.001f); const int i = (int) k;
    return lerp(v[i], v[i + 1], k - i);
}

struct Frame {
    Vec mag = Vec(B), env = Vec(B), tmp = Vec(B);
    std::vector<cf> spec = std::vector<cf>(N);
    std::vector<int> peaks;
};

// The sidechain is the carrier: its bins are only ever scaled, never moved or re-phased,
// so its pitch is reproduced exactly. The algorithms decide what timbre it wears.
class Channel {
public:
    Channel() {
        for (int i = 0; i < N; ++i) win[i] = std::sqrt(0.5f - 0.5f * std::cos(2 * PI * i / N));
        A.peaks.reserve(B); Bf.peaks.reserve(B);
    }
    float process(float x, float y, float t, int mode, float texture) {
        inA[pos] = x; inB[pos] = y;
        const float y0 = out[pos];
        out[pos] = 0;
        pos = (pos + 1) % N;
        if (++count == H) { count = 0; frame(t, mode, texture); }
        return y0;
    }

private:
    Vec inA = Vec(N), inB = Vec(N), out = Vec(N), win = Vec(N);
    Vec T = Vec(B), melt = Vec(B), ca = Vec(B), cb = Vec(B), comb = Vec(B), res = Vec(B);
    Frame A, Bf;
    std::vector<cf> work = std::vector<cf>(N);
    int pos = 0, count = 0;

    void analyse(const Vec& in, Frame& f) {
        for (int i = 0; i < N; ++i) f.spec[i] = in[(pos + i) % N] * win[i];
        fft(f.spec, false);
        for (int k = 0; k < B; ++k) f.mag[k] = std::abs(f.spec[k]);
        // peak envelope: the formant outline running over the harmonics
        for (int k = 0; k < B; ++k)
            f.tmp[k] = *std::max_element(f.mag.begin() + std::max(0, k - 6), f.mag.begin() + std::min(B, k + 7));
        for (int k = 0; k < B; ++k) {
            float s = 0;
            for (int d = -4; d <= 4; ++d) s += f.tmp[std::clamp(k + d, 0, B - 1)];
            f.env[k] = s / 9;
        }
        // tonal peaks only: a local maximum that stands well clear of its surroundings
        f.peaks.clear();
        for (int k = 2; k < B - 2; ++k) {
            const float m = f.mag[k];
            if (m < 1e-2f || m <= f.mag[k-1] || m < f.mag[k+1] || m <= f.mag[k-2] || m < f.mag[k+2]) continue;
            float mean = 0;
            for (int d = -10; d <= 10; ++d) mean += f.mag[std::clamp(k + d, 0, B - 1)];
            if (m > 2.5f * mean / 21) f.peaks.push_back(k);
        }
    }

    float centroid(const Vec& m) {
        float s = 0, w = 1e-9f;
        for (int k = 1; k < B; ++k) { s += k * m[k] * m[k]; w += m[k] * m[k]; }
        return std::max(s / w, 1.0f);
    }

    // target level for every bin, from envelopes only, so no source pitch leaks in
    void shape(float t, int mode) {
        const Vec &a = A.env, &b = Bf.env;
        switch (mode) {
        case Orbit: {   // rotate the two closed spectral loops into alignment, then morph radius
            int best = 0; float score = -1;
            for (int s = -40; s <= 40; ++s) {
                float c = 0;
                for (int k = 0; k < 500; ++k) c += a[k] * b[std::max(0, k + s)];
                c /= 1.0f + 0.02f * std::abs(s);
                if (c > score) { score = c; best = s; }
            }
            for (int k = 0; k < B; ++k) T[k] = geo(at(a, k - t * best), at(b, k + (1 - t) * best), t);
        } break;
        case Transport: {   // envelope energy travels along frequency (optimal transport)
            float sa = 0, sb = 0;
            for (int k = 0; k < B; ++k) { sa += a[k]; sb += b[k]; ca[k] = sa; cb[k] = sb; }
            std::fill(T.begin(), T.end(), 0.0f);
            if (sa < 1e-6f || sb < 1e-6f) break;
            int i = 0, j = 0; float done = 0;
            while (i < B && j < B) {
                const float na = ca[i] / sa, nb = cb[j] / sb, next = std::min(na, nb);
                const float p = lerp((float) i, (float) j, t), q = (next - done) * lerp(sa, sb, t);
                const int lo = (int) p;
                T[lo] += q * (1 - (p - lo));
                if (lo + 1 < B) T[lo + 1] += q * (p - lo);
                done = next;
                if (na <= next) ++i;
                if (nb <= next) ++j;
            }
        } break;
        case Partials:   // the nth harmonic of A hands its level to the nth harmonic of B
            for (int k = 0; k < B; ++k) T[k] = geo(a[k], b[k], t);
            for (size_t n = 0; n < std::min(A.peaks.size(), Bf.peaks.size()); ++n) {
                const int q = Bf.peaks[n];
                for (int k = std::max(0, q - 3); k < std::min(B, q + 4); ++k)
                    T[k] = geo(A.mag[A.peaks[n]], b[q], t);
            }
            break;
        case Formant: {   // resonances scale toward each other
            const float r = std::clamp(centroid(a) / centroid(b), 0.25f, 4.0f);
            for (int k = 0; k < B; ++k)
                T[k] = geo(at(a, k * std::pow(r, t)), at(b, k * std::pow(r, t - 1)), t);
        } break;
        case DNA:   // lows mutate first, highs keep A's character longest
            for (int k = 0; k < B; ++k)
                T[k] = geo(a[k], b[k], smooth(t * 2 - std::sqrt((float) k / B)));
            break;
        case Contagion:
            for (int k = 0; k < B; ++k)
                T[k] = geo(a[k], b[k], smooth((t * 1.3f - a[k] / (a[k] + b[k] + 1e-9f)) / 0.3f));
            break;
        default:   // Melt
            for (int k = 0; k < B; ++k) {
                melt[k] += (0.03f + 0.5f * std::sqrt((float) k / B)) * (geo(a[k], b[k], t) - melt[k]);
                T[k] = melt[k];
            }
        }
    }

    void frame(float t, int mode, float texture) {
        analyse(inA, A); analyse(inB, Bf);
        shape(t, mode);
        std::fill(work.begin(), work.end(), cf());
        std::fill(comb.begin(), comb.end(), 0.0f);

        // dress each sidechain partial in the target level
        for (int q : Bf.peaks) {
            const float g = std::min(T[q] / (Bf.env[q] + 1e-7f), 30.0f);
            for (int k = std::max(0, q - 3); k < std::min(B, q + 4); ++k) {
                work[k] = Bf.spec[k] * g;
                comb[k] = std::max(comb[k], 1 - std::abs(k - q) / 4.0f);
            }
        }
        // A's breath, grit and attacks, filtered through the sidechain's pitches
        for (int k = 0; k < B; ++k) res[k] = 1;
        for (int q : A.peaks)
            for (int k = std::max(0, q - 2); k < std::min(B, q + 3); ++k) res[k] = 0;
        for (int k = 0; k < B; ++k) work[k] += A.spec[k] * (res[k] * comb[k] * texture * 3 * (1 - t));

        // loudness follows a straight path between the two sources
        float ea = 0, eb = 0, em = 1e-9f;
        for (int k = 0; k < B; ++k) { ea += A.mag[k] * A.mag[k]; eb += Bf.mag[k] * Bf.mag[k]; em += std::norm(work[k]); }
        const float g = std::min(std::sqrt(lerp(ea, eb, t) / em), 8.0f);
        const float wa = smooth(1 - t / 0.08f), wb = smooth(1 - (1 - t) / 0.08f);
        for (int k = 0; k < B; ++k)
            work[k] = work[k] * (g * (1 - wa - wb)) + A.spec[k] * wa + Bf.spec[k] * wb;

        for (int k = 1; k < N / 2; ++k) work[N - k] = std::conj(work[k]);
        fft(work, true);
        for (int i = 0; i < N; ++i) out[(pos + i) % N] += work[i].real() * win[i] * 0.5f;
    }
};
}
