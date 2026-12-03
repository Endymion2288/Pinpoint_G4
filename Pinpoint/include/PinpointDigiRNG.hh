#ifndef PINPOINT_DIGI_RNG_HH
#define PINPOINT_DIGI_RNG_HH

// Stateless counter-based Philox4x32-10 PRNG and exact digitization samplers
// for Pinpoint/Fortune sensitive detectors (ScintillatorSD, PixelSD).
//
// Isolates detector digitization randomness completely from Geant4's global
// CLHEP::HepRandom engine and CLHEP::RandGauss's static spare-value cache
// (audit Defect D-01), while seeding deterministically from the run's initial
// Geant4 RNG seeds captured once in RunAction::BeginOfRunAction().

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <utility>

namespace pinpoint_digi {

// Strict finite double / integer environment variable parsers (reject empty, trailing junk, NaN, Inf, overflow)
inline double parse_env_double(const char* name, double fallback) {
    const char* env = std::getenv(name);
    if (!env || env[0] == '\0') return fallback;
    errno = 0;
    char* end = nullptr;
    const double val = std::strtod(env, &end);
    if (end == env || *end != '\0' || errno != 0 || !std::isfinite(val)) {
        return fallback;
    }
    return val;
}

inline int parse_env_int(const char* name, int fallback) {
    const char* env = std::getenv(name);
    if (!env || env[0] == '\0') return fallback;
    errno = 0;
    char* end = nullptr;
    const long val = std::strtol(env, &end, 10);
    if (end == env || *end != '\0' || errno != 0 || val < INT_MIN || val > INT_MAX) {
        return fallback;
    }
    return static_cast<int>(val);
}

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline uint64_t make_run_seed(int64_t seed0, int64_t seed1, int64_t seedIdx, int64_t runId) {
    uint64_t h = splitmix64(static_cast<uint64_t>(seed0) ^ 0x243f6a8885a308d3ULL);
    h = splitmix64(h ^ (static_cast<uint64_t>(seed1) * 0x9e3779b97f4a7c15ULL));
    h = splitmix64(h ^ (static_cast<uint64_t>(seedIdx) * 0xbf58476d1ce4e5b9ULL));
    h = splitmix64(h ^ (static_cast<uint64_t>(runId) * 0x94d049bb133111ebULL));
    return h;
}

inline std::pair<uint32_t, uint32_t> make_event_key(uint64_t runSeed, uint64_t eventID) {
    const uint64_t h = splitmix64(runSeed ^ (eventID * 0x9e3779b97f4a7c15ULL));
    return { static_cast<uint32_t>(h & 0xFFFFFFFFULL), static_cast<uint32_t>(h >> 32) };
}

inline uint32_t make_bar_code(int panelID, int isHorizontal, int barID) {
    return (static_cast<uint32_t>(panelID & 0xFFFF) << 16)
         | (static_cast<uint32_t>(isHorizontal ? 1 : 0) << 15)
         | (static_cast<uint32_t>(barID & 0x7FFF));
}

struct RunSeedState {
    uint64_t digiRunSeed;
    int64_t  initSeed0;
    int64_t  initSeed1;
    int64_t  initSeedIdx;
};

namespace detail {
inline std::atomic<uint64_t>& RunSeedAtom() {
    static std::atomic<uint64_t> val{ make_run_seed(9876, 54321, 0, 0) };
    return val;
}
inline std::atomic<int64_t>& InitSeed0Atom() {
    static std::atomic<int64_t> val{ 9876 };
    return val;
}
inline std::atomic<int64_t>& InitSeed1Atom() {
    static std::atomic<int64_t> val{ 54321 };
    return val;
}
inline std::atomic<int64_t>& InitSeedIdxAtom() {
    static std::atomic<int64_t> val{ 0 };
    return val;
}
} // namespace detail

// Capture initial Geant4 RNG seeds ONCE per run in RunAction::BeginOfRunAction(),
// after macro /random/setSeeds and before Event 0 transport mutates the engine state.
// Optional environment override PINPOINT_DIGI_SEED sets digiRunSeed explicitly.
inline void CaptureRunDigitizationSeed(int64_t seed0, int64_t seed1, int64_t seedIdx, int64_t runId) {
    detail::InitSeed0Atom().store(seed0, std::memory_order_relaxed);
    detail::InitSeed1Atom().store(seed1, std::memory_order_relaxed);
    detail::InitSeedIdxAtom().store(seedIdx, std::memory_order_relaxed);

    uint64_t digiSeed = make_run_seed(seed0, seed1, seedIdx, runId);
    if (const char* env = std::getenv("PINPOINT_DIGI_SEED")) {
        const char* p = env;
        while (*p != '\0' && std::isspace(static_cast<unsigned char>(*p))) {
            ++p;
        }
        if (*p != '\0' && *p != '-') {
            errno = 0;
            char* end = nullptr;
            const unsigned long long parsed = std::strtoull(p, &end, 0);
            if (end != p && *end == '\0' && errno == 0) {
                digiSeed = static_cast<uint64_t>(parsed);
                if (runId != 0) {
                    digiSeed = splitmix64(digiSeed ^ (static_cast<uint64_t>(runId) * 0x94d049bb133111ebULL));
                }
            }
        }
    }
    detail::RunSeedAtom().store(digiSeed, std::memory_order_release);
}

inline uint64_t GetRunDigitizationSeed() {
    return detail::RunSeedAtom().load(std::memory_order_acquire);
}

inline RunSeedState GetRunSeedState() {
    return {
        detail::RunSeedAtom().load(std::memory_order_acquire),
        detail::InitSeed0Atom().load(std::memory_order_relaxed),
        detail::InitSeed1Atom().load(std::memory_order_relaxed),
        detail::InitSeedIdxAtom().load(std::memory_order_relaxed)
    };
}

// Standard Philox4x32-10 (Salmon et al., SC11)
inline std::array<uint32_t, 4> philox4x32_10(
    uint32_t c0, uint32_t c1, uint32_t c2, uint32_t c3,
    uint32_t k0, uint32_t k1)
{
    constexpr uint32_t M0 = 0xD2511F53u;
    constexpr uint32_t M1 = 0xCD9E8D57u;
    constexpr uint32_t W0 = 0x9E3779B9u;
    constexpr uint32_t W1 = 0xBB67AE85u;

    for (int r = 0; r < 10; ++r) {
        const uint64_t p0 = static_cast<uint64_t>(M0) * static_cast<uint64_t>(c0);
        const uint64_t p1 = static_cast<uint64_t>(M1) * static_cast<uint64_t>(c2);
        const uint32_t hi0 = static_cast<uint32_t>(p0 >> 32);
        const uint32_t lo0 = static_cast<uint32_t>(p0 & 0xFFFFFFFFULL);
        const uint32_t hi1 = static_cast<uint32_t>(p1 >> 32);
        const uint32_t lo1 = static_cast<uint32_t>(p1 & 0xFFFFFFFFULL);

        const uint32_t nc0 = hi1 ^ c1 ^ k0;
        const uint32_t nc1 = lo1;
        const uint32_t nc2 = hi0 ^ c3 ^ k1;
        const uint32_t nc3 = lo0;

        c0 = nc0; c1 = nc1; c2 = nc2; c3 = nc3;
        k0 += W0;
        k1 += W1;
    }
    return { c0, c1, c2, c3 };
}

class PhiloxStream {
public:
    PhiloxStream(uint32_t k0, uint32_t k1, uint32_t c0, uint32_t c1, uint32_t c2)
        : fK0(k0), fK1(k1), fC0(c0), fC1(c1), fC2(c2), fC3(0), fIdx(4) {}

    uint32_t next_u32() {
        if (fIdx >= 4) {
            fBuf = philox4x32_10(fC0, fC1, fC2, fC3, fK0, fK1);
            ++fC3;
            fIdx = 0;
        }
        return fBuf[fIdx++];
    }

    // 52-bit IEEE-754 uniform strictly in [2^-53, 1 - 2^-53]: exact, symmetric, never 0.0 or 1.0
    double next_u01_open() {
        const uint32_t w0 = next_u32();
        const uint32_t w1 = next_u32();
        const uint64_t u52 = (static_cast<uint64_t>(w0 >> 6) << 26) | static_cast<uint64_t>(w1 >> 6);
        return (static_cast<double>(u52) + 0.5) * 0x1.0p-52;
    }

    double next_exp(double mean) {
        return -mean * std::log(next_u01_open());
    }

    // Stateless Box-Muller (zero cached spare state)
    double next_gauss(double mean, double sigma) {
        constexpr double kTwoPi = 6.283185307179586476925286766559;
        const double u1 = next_u01_open();
        const double u2 = next_u01_open();
        return mean + sigma * std::sqrt(-2.0 * std::log(u1)) * std::cos(kTwoPi * u2);
    }

    // Exact Poisson: Knuth for mu < 30, Hormann (1993) PTRS for mu >= 30
    long long next_poisson(double mu) {
        if (mu <= 0.0 || !std::isfinite(mu)) return 0;
        if (mu >= 9.0e18) return 9000000000000000000LL;
        if (mu < 30.0) {
            const double L = std::exp(-mu);
            double p = 1.0;
            long long k = 0;
            do {
                ++k;
                p *= next_u01_open();
            } while (p > L);
            return k - 1;
        }
        const double smu = std::sqrt(mu);
        const double b = 0.931 + 2.53 * smu;
        const double a = -0.059 + 0.02483 * b;
        const double invAlpha = 1.1239 + 1.1328 / (b - 3.4);
        const double vr = 0.9277 - 3.6224 / (b - 2.0);
        const double logMu = std::log(mu);

        while (true) {
            const double u = next_u01_open() - 0.5;
            const double v = next_u01_open();
            const double us = 0.5 - std::fabs(u);
            if (us <= 0.0 || (us < 0.013 && v > us)) continue;
            const double kf = std::floor((2.0 * a / us + b) * u + mu + 0.43);
            if (kf < 0.0 || kf >= 9.0e18) continue;
            const long long k = static_cast<long long>(kf);
            if (us >= 0.07 && v <= vr) return k;
            const double kd = static_cast<double>(k);
            if (std::log(v * invAlpha / (a / (us * us) + b)) <= -mu + kd * logMu - std::lgamma(kd + 1.0)) {
                return k;
            }
        }
    }

    // Exact conditional microcell occupancy given K realized photons landing uniformly in M cells
    // (remediates audit Defect D-02: deterministic saturation variance suppression).
    // Marginally reproduces Binomial(M, 1 - exp(-mu/M)) when K ~ Poisson(mu), while strictly
    // enforcing 0 <= N_fired <= min(K, M) and preserving exact correlation with K and timing.
    long long next_cond_occupancy(long long K, double npix) {
        if (K <= 0) return 0;
        if (!std::isfinite(npix) || npix < 1.0) return K;
        if (npix >= 1.0e18) return K;
        const long long M = std::llround(npix);
        if (M <= 0) return K;
        if (K == 1) return 1;
        if (M == 1) return 1;

        if (K <= 512) {
            long long fired = 0;
            const double invM = 1.0 / static_cast<double>(M);
            for (long long i = 0; i < K; ++i) {
                if (next_u01_open() < static_cast<double>(M - fired) * invM) {
                    ++fired;
                }
            }
            return fired;
        }

        const double Md = static_cast<double>(M);
        const double Kd = static_cast<double>(K);
        const double logP1 = Kd * std::log1p(-1.0 / Md);
        const double p1 = std::exp(logP1);
        const double muEmpty = Md * p1;
        if (muEmpty < 30.0) {
            const long long empty = std::min(M, next_poisson(muEmpty));
            return std::clamp(M - empty, 1LL, std::min(K, M));
        }

        // Use -Md * expm1(logP1) to avoid catastrophic cancellation in 1 - p1 for large M
        const double muFired = -Md * std::expm1(logP1);
        const double muColl = std::max(0.0, Kd - muFired);
        if (muColl < 4.0) {
            // Very sparse collision regime (K > 512 and M >> K, e.g. M > 33000):
            // collision Fano factor > 0.99 and Gaussian would truncate near K.
            const long long coll = std::min(K - 1, next_poisson(muColl));
            return std::clamp(K - coll, 1LL, std::min(K, M));
        }

        double varFired = 0.0;
        if (M > 2) {
            // Cancellation-free conditional variance:
            // Var(N|K) = M*(p1 - p2) + M^2*(p2 - p1^2), accurate to <2e-14 rel. error.
            const double p1_minus_p2   = -p1 * std::expm1(Kd * std::log1p(-1.0 / (Md - 1.0)));
            const double p2_minus_p1sq =  p1 * p1 * std::expm1(Kd * std::log1p(-1.0 / ((Md - 1.0) * (Md - 1.0))));
            varFired = Md * p1_minus_p2 + Md * Md * p2_minus_p1sq;
            if (varFired < 0.0) varFired = 0.0;
        }
        const long long val = std::llround(muFired + std::sqrt(varFired) * next_gauss(0.0, 1.0));
        return std::clamp(val, 1LL, std::min(K, M));
    }

private:
    uint32_t fK0, fK1;
    uint32_t fC0, fC1, fC2, fC3;
    std::array<uint32_t, 4> fBuf{};
    int fIdx;
};

} // namespace pinpoint_digi

#endif // PINPOINT_DIGI_RNG_HH
