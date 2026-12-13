#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <boost/program_options.hpp>
#include "chisurfmd/core/Vec.h"
#include "chisurfmd/core/ParticleOriented.h"
namespace po = boost::program_options;
// ============================================================
// Interaction types and configuration
// ============================================================
enum class RefInteractionType { EP, EA, OP, OA };
inline const char* interactionName(RefInteractionType type) {
    switch (type) {
        case RefInteractionType::EP: return "EP";
        case RefInteractionType::EA: return "EA";
        case RefInteractionType::OP: return "OP";
        case RefInteractionType::OA: return "OA";
    }
    throw std::runtime_error("Unknown TabularDFT interaction type");
}
inline std::string interactionFilename(RefInteractionType type) {
    return std::string("E_all_") + interactionName(type) + ".dat";
}
// ============================================================
// Interpolation schemes
//
// Angular:
//   Bilinear        four node values, the historic behaviour; the
//                   energy is C0 and its derivatives jump at every
//                   integer degree.
//   BicubicPeriodic periodic Catmull-Rom through 4x4 node values;
//                   C1 in the angles, so the torques are continuous.
//
// Radial (per raw angular node):
//   Linear          historic piecewise linear interpolation; dU/dr
//                   is a staircase with one step per tabulated R.
//   Pchip           monotone cubic Hermite (Fritsch-Carlson):
//                   C1 and overshoot-free.
//   Cubic           cubic Hermite with centred finite-difference
//                   tangents: C1 but not monotone.
// ============================================================
enum class AngularInterpolation {
    Bilinear,
    BicubicPeriodic
};
enum class RadialInterpolation {
    Linear,
    Pchip,
    Cubic
};
inline AngularInterpolation parseAngularInterpolation(const std::string& s) {
    if (s == "bilinear") return AngularInterpolation::Bilinear;
    if (s == "bicubic") return AngularInterpolation::BicubicPeriodic;
    throw std::runtime_error("unknown angular interpolation: " + s);
}
inline RadialInterpolation parseRadialInterpolation(const std::string& s) {
    if (s == "linear") return RadialInterpolation::Linear;
    if (s == "pchip") return RadialInterpolation::Pchip;
    if (s == "cubic") return RadialInterpolation::Cubic;
    throw std::runtime_error("unknown radial interpolation: " + s);
}
inline const char* angularInterpolationName(AngularInterpolation i) {
    switch (i) {
        case AngularInterpolation::Bilinear: return "bilinear";
        case AngularInterpolation::BicubicPeriodic: return "bicubic";
    }
    return "?";
}
inline const char* radialInterpolationName(RadialInterpolation i) {
    switch (i) {
        case RadialInterpolation::Linear: return "linear";
        case RadialInterpolation::Pchip: return "pchip";
        case RadialInterpolation::Cubic: return "cubic";
    }
    return "?";
}
// ------------------------------------------------------------
// Continuation of every raw radial curve beyond its last sample:
//
//   Power6  U = -C r^-6 (historic), C fitted to the outermost
//           extrapolationPoints samples.
//   Morse   D (e^{-2 alpha (r - re)} - 2 e^{-alpha (r - re)}),
//           re at the minimum of the tabulated curve, D and alpha
//           fitted to the same outermost samples.
// ------------------------------------------------------------
enum class TailModel {
    Power6,
    Morse
};
inline TailModel parseTailModel(const std::string& s) {
    if (s == "power6" || s == "r6") return TailModel::Power6;
    if (s == "morse") return TailModel::Morse;
    throw std::runtime_error("unknown tail model: " + s);
}
inline const char* tailModelName(TailModel m) {
    switch (m) {
        case TailModel::Power6: return "power6";
        case TailModel::Morse: return "morse";
    }
    return "?";
}
template<typename T>
RefInteractionType getRefInteractionType(
    const ParticleOriented<T>& p1,
    const ParticleOriented<T>& p2
) {
    const bool equal = p1.handedness == p2.handedness;
    const bool parallel = p1.alignment == p2.alignment;
    if (equal) return parallel ? RefInteractionType::EP : RefInteractionType::EA;
    return parallel ? RefInteractionType::OP : RefInteractionType::OA;
}
template<typename T>
struct TabularDFTConfig {
    T isolatedHelixEnergyEV;
    bool inputEnergyIsBinding;
    T E0;                    // eV
    T L0;                    // Angstrom
    T cutoff;                // reduced distance
    T zeta;                  // Angstrom
    T zetaTolerance;
    int screwStepDeg;
    bool requireFullAngularCoverage;
    bool extrapolateTail;      // continue beyond the last R
    int extrapolationPoints;   // outermost R samples used for the tail fit
    TailModel tailModel;       // Power6 (-C/R^6) or Morse
    bool energyShift;          // U(r) - U(r_c): removes the energy step
    bool switchOn;             // quintic switch on [switchStart, cutoff]
    T switchStart;             // reduced; <= 0 -> 0.9 * cutoff
    AngularInterpolation angularInterpolation;  // default: bilinear
    RadialInterpolation radialInterpolation;    // default: linear
};

// ------------------------------------------------------------
// Fixed reference-data assumptions.
// Change them here if a future dataset uses different units/settings.
// ------------------------------------------------------------
namespace TabularDFTDefaults {
inline constexpr long double isolatedHelixEnergyEV = -6227.1749L;
inline constexpr bool inputEnergyIsBinding = false;
inline constexpr long double E0 = 0.4L;               // eV
inline constexpr long double L0 = 7.0L;               // Angstrom
inline constexpr long double cutoffAngstrom = 20.0L;  // Angstrom
inline constexpr long double zeta = 0.0L;             // Angstrom
inline constexpr long double zetaTolerance = 1e-8L;
inline constexpr int screwStepDeg = 20;
inline constexpr bool requireFullAngularCoverage = true;
inline constexpr bool extrapolateTail = false;
inline constexpr int extrapolationPoints = 4;
inline constexpr TailModel tailModel = TailModel::Power6;
inline constexpr bool energyShift = false;
inline constexpr bool switchOn = false;
inline constexpr long double switchStart = -1.0L;  // -> 0.9 * cutoff
inline constexpr AngularInterpolation angularInterpolation =
    AngularInterpolation::Bilinear;
inline constexpr RadialInterpolation radialInterpolation =
    RadialInterpolation::Linear;
}

// ------------------------------------------------------------
inline int inferScrewDirection(RefInteractionType type) {
    // Equal-handed interactions:    EP, EA -> +1
    // Opposite-handed interactions: OP, OA -> -1
    switch (type) {
        case RefInteractionType::EP:
        case RefInteractionType::EA:
            return +1;

        case RefInteractionType::OP:
        case RefInteractionType::OA:
            return -1;
    }

    throw std::runtime_error("Unknown TabularDFT interaction type");
}

// ------------------------------------------------------------
template<typename T>
TabularDFTConfig<T> defaultTabularDFTConfig() {
    return {
        static_cast<T>(TabularDFTDefaults::isolatedHelixEnergyEV),
        TabularDFTDefaults::inputEnergyIsBinding,
        static_cast<T>(TabularDFTDefaults::E0),
        static_cast<T>(TabularDFTDefaults::L0),
        static_cast<T>(
            TabularDFTDefaults::cutoffAngstrom /
            TabularDFTDefaults::L0
        ),
        static_cast<T>(TabularDFTDefaults::zeta),
        static_cast<T>(TabularDFTDefaults::zetaTolerance),
        TabularDFTDefaults::screwStepDeg,
        TabularDFTDefaults::requireFullAngularCoverage,
        TabularDFTDefaults::extrapolateTail,
        TabularDFTDefaults::extrapolationPoints,
        TabularDFTDefaults::tailModel,
        TabularDFTDefaults::energyShift,
        TabularDFTDefaults::switchOn,
        static_cast<T>(TabularDFTDefaults::switchStart),
        TabularDFTDefaults::angularInterpolation,
        TabularDFTDefaults::radialInterpolation
    };
}
// ============================================================
// Small helpers and data types
// ============================================================
inline int positiveModulo(int x, int period) {
    const int r = x % period;
    return r < 0 ? r + period : r;
}
template<typename T>
T radiansToWrappedDegrees(T angle) {
    constexpr T degPerRad =
        static_cast<T>(180.0L / 3.141592653589793238462643383279502884L);
    angle = std::fmod(angle * degPerRad, T{360});
    return angle < T{0} ? angle + T{360} : angle;
}
template<typename T>
struct RadialPoint {
    T r;       // R / L0
    T energy;  // E_binding / E0
};
template<typename T>
using RadialCurve = std::vector<RadialPoint<T>>;
struct AngularKey {
    int phi1 = 0;
    int phi2 = 0;
    bool operator<(const AngularKey& other) const {
        return phi1 != other.phi1 ? phi1 < other.phi1 : phi2 < other.phi2;
    }
    bool operator==(const AngularKey& other) const {
        return phi1 == other.phi1 && phi2 == other.phi2;
    }
};
template<typename T>
struct TabulatedValue {
    T energy = T{0};
    T dUdr = T{0};
    T dUdPhi1 = T{0}; // per radian
    T dUdPhi2 = T{0}; // per radian
};
// ============================================================
// One screw-periodic reference table
// ============================================================
template<typename T>
class ScrewPeriodicReferenceTable {
public:
    ScrewPeriodicReferenceTable(
        const std::string& filename,
        const TabularDFTConfig<T>& cfg,
        int screwDirection
    )
        : m_expandedToRaw(360 * 360),
          m_screwStepDeg(cfg.screwStepDeg),
          m_screwDirection(screwDirection),
          m_cutoff(cfg.cutoff),
          m_energyShift(cfg.energyShift),
          m_switchOn(cfg.switchOn),
          m_switchStart(
              cfg.switchStart > T{0} ? cfg.switchStart : T{0.9} * cfg.cutoff),
          m_extrapolateTail(cfg.extrapolateTail),
          m_tailPoints(cfg.extrapolationPoints),
          m_tailModel(cfg.tailModel),
          m_angular(cfg.angularInterpolation),
          m_radial(cfg.radialInterpolation)
    {
        validate(cfg);
        if (m_switchOn && !(m_switchStart < m_cutoff)) {
            throw std::runtime_error(
                "TabularDFT switch start (" +
                std::to_string(m_switchStart) +
                " reduced) must be below the cutoff (" +
                std::to_string(m_cutoff) + " reduced)"
            );
        }
        readRawTable(filename, cfg);
        buildScrewCoverage();
        if (cfg.requireFullAngularCoverage && m_missingAngularNodes > 0) {
            throw std::runtime_error(
                "Incomplete screw-expanded angular grid in " + filename +
                ": missing " + std::to_string(m_missingAngularNodes) +
                " of 129600 nodes."
            );
        }
    }
    std::size_t missingAngularNodes() const {
        return m_missingAngularNodes;
    }
    // Largest tabulated R (reduced units). Beyond it the table ends:
    // either the fitted tail or U = 0 is used.
    T maxTabulatedRadius() const {
        return m_maxRawRadius;
    }
    // --------------------------------------------------------
    // U(phi1, phi2, r):
    //   1. convert MD angles from radians to [0,360) degrees
    //   2. evaluate the four neighboring integer angular nodes
    //   3. bilinearly interpolate energy and radial derivative
    //   4. differentiate the same bilinear surface for torques
    // --------------------------------------------------------
    TabulatedValue<T> evaluate(T r, T phi1Rad, T phi2Rad) const {
        TabulatedValue<T> value = evaluateRaw(r, phi1Rad, phi2Rad);
        if (m_energyShift) {
            // U(r) - U(r_c): the subtracted term is constant in r but
            // not in the angles, so dU/dr is unchanged and the angular
            // derivatives lose their value at r_c.
            const TabulatedValue<T> atCutoff =
                evaluateRaw(m_cutoff, phi1Rad, phi2Rad);
            value.energy -= atCutoff.energy;
            value.dUdPhi1 -= atCutoff.dUdPhi1;
            value.dUdPhi2 -= atCutoff.dUdPhi2;
        }
        if (m_switchOn && r > m_switchStart) {
            const T width = m_cutoff - m_switchStart;
            const T t = (r - m_switchStart) / width;
            const T s = switchValue(t);
            const T ds = switchDerivative(t) / width;
            value.dUdr = value.dUdr * s + value.energy * ds;
            value.energy *= s;
            value.dUdPhi1 *= s;
            value.dUdPhi2 *= s;
        }
        return value;
    }
    T cutoff() const { return m_cutoff; }
private:
    // Quintic switch S(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5 on
    // [switchStart, cutoff]: C2 in U, C1 in the force (same function as
    // in ChiMorse).
    static T switchValue(T t) {
        t = std::clamp(t, T{0}, T{1});
        const T t3 = t * t * t;
        const T t4 = t3 * t;
        const T t5 = t4 * t;
        return T{1} - T{10} * t3 + T{15} * t4 - T{6} * t5;
    }
    static T switchDerivative(T t) {
        t = std::clamp(t, T{0}, T{1});
        const T s = T{1} - t;
        return T{-30} * t * t * s * s;
    }
    // Untreated table evaluation.
    TabulatedValue<T> evaluateRaw(T r, T phi1Rad, T phi2Rad) const {
        const T phi1 = radiansToWrappedDegrees(phi1Rad);
        const T phi2 = radiansToWrappedDegrees(phi2Rad);
        const T f1 = std::floor(phi1);
        const T f2 = std::floor(phi2);
        const int p10 = static_cast<int>(f1) % 360;
        const int p20 = static_cast<int>(f2) % 360;
        const T a = phi1 - f1;
        const T b = phi2 - f2;
        constexpr T degPerRad =
            static_cast<T>(180.0L / 3.141592653589793238462643383279502884L);

        TabulatedValue<T> out;

        if (m_angular == AngularInterpolation::Bilinear) {
            const int p11 = (p10 + 1) % 360;
            const int p21 = (p20 + 1) % 360;
            const auto v00 = evaluateAngularNode(p10, p20, r);
            const auto v10 = evaluateAngularNode(p11, p20, r);
            const auto v01 = evaluateAngularNode(p10, p21, r);
            const auto v11 = evaluateAngularNode(p11, p21, r);
            out.energy = bilinear(
                v00.first, v10.first, v01.first, v11.first, a, b
            );
            out.dUdr = bilinear(
                v00.second, v10.second, v01.second, v11.second, a, b
            );
            const T dPhi1Deg =
                (T{1} - b) * (v10.first - v00.first) +
                b * (v11.first - v01.first);
            const T dPhi2Deg =
                (T{1} - a) * (v01.first - v00.first) +
                a * (v11.first - v10.first);
            out.dUdPhi1 = dPhi1Deg * degPerRad;
            out.dUdPhi2 = dPhi2Deg * degPerRad;
            return out;
        }

        // Periodic bicubic (Catmull-Rom): 4x4 node values, C1.
        static constexpr int offset[4] = {-1, 0, 1, 2};
        T wa[4], dwa[4], wb[4], dwb[4];
        catmullRomWeights(a, wa, dwa);
        catmullRomWeights(b, wb, dwb);

        T dPhi1Deg = T{0};
        T dPhi2Deg = T{0};
        for (int i = 0; i < 4; ++i) {
            const int n1 = positiveModulo(p10 + offset[i], 360);
            for (int j = 0; j < 4; ++j) {
                const int n2 = positiveModulo(p20 + offset[j], 360);
                const auto value = evaluateAngularNode(n1, n2, r);
                const T w = wa[i] * wb[j];
                out.energy += w * value.first;
                out.dUdr += w * value.second;
                dPhi1Deg += dwa[i] * wb[j] * value.first;
                dPhi2Deg += wa[i] * dwb[j] * value.first;
            }
        }
        out.dUdPhi1 = dPhi1Deg * degPerRad;
        out.dUdPhi2 = dPhi2Deg * degPerRad;
        return out;
    }
private:
    // One raw angular node: its radial samples and the amplitude of
    // the r^-6 tail continuation (0 when extrapolation is disabled).
    struct RawCurve {
        RadialCurve<T> points;
        T tailCoefficient = T{0};   // Power6: U = -C r^-6
        // Morse tail; valid only when morseValid is true.
        T tailD = T{0};
        T tailRe = T{0};
        T tailAlpha = T{0};
        bool morseValid = false;
        // Node tangents for the cubic radial schemes (empty for linear).
        std::vector<T> tangents;
    };
    using CurveMap = std::map<AngularKey, RawCurve>;
    CurveMap m_rawCurves;
    // Heap-backed 360 x 360 lookup. Each expanded node stores the raw
    // angular nodes that contribute to it after screw expansion.
    std::vector<std::vector<AngularKey>> m_expandedToRaw;
    int m_screwStepDeg;
    int m_screwDirection;
    bool m_extrapolateTail = false;
    int m_tailPoints = 4;
    TailModel m_tailModel = TailModel::Power6;
    T m_cutoff = T{0};
    bool m_energyShift = false;
    bool m_switchOn = false;
    T m_switchStart = T{0};
    AngularInterpolation m_angular = AngularInterpolation::Bilinear;
    RadialInterpolation m_radial = RadialInterpolation::Linear;
    std::size_t m_missingAngularNodes = 0;
    T m_maxRawRadius = T{0};
    static std::size_t angularIndex(int phi1, int phi2) {
        return static_cast<std::size_t>(phi1 * 360 + phi2);
    }
    static T bilinear(
        T v00, T v10, T v01, T v11,
        T a, T b
    ) {
        return
            (T{1} - a) * (T{1} - b) * v00 +
            a * (T{1} - b) * v10 +
            (T{1} - a) * b * v01 +
            a * b * v11;
    }
    void validate(const TabularDFTConfig<T>& cfg) const {
        if (!(cfg.E0 > T{0})) {
            throw std::runtime_error("dftb.epsilonEV must be > 0");
        }
        if (!(cfg.L0 > T{0})) {
            throw std::runtime_error("dftb.sigmaAngstrom must be > 0");
        }
        if (cfg.screwStepDeg <= 0 || 360 % cfg.screwStepDeg != 0) {
            throw std::runtime_error(
                "dftb.screwStepDeg must be positive and divide 360"
            );
        }
        if (m_screwDirection != 1 && m_screwDirection != -1) {
            throw std::runtime_error("screwDirection must be +1 or -1");
        }
        if (m_extrapolateTail && m_tailPoints < 2) {
            throw std::runtime_error(
                "dftb.extrapolationPoints must be at least 2"
            );
        }
    }
    // --------------------------------------------------------
    // Read only the selected zeta slice and convert to reduced units:
    //
    // E_binding = E_pair - 2 E_isolated
    // r*        = R / L0
    // U*        = E_binding / E0
    // --------------------------------------------------------
    void readRawTable(
        const std::string& filename,
        const TabularDFTConfig<T>& cfg
    ) {
        std::ifstream input(filename);
        if (!input) {
            throw std::runtime_error(
                "Could not open reference potential file: " + filename
            );
        }
        T phi1, phi2, zeta, R, inputEnergy;
        std::size_t accepted = 0;
        while (input >> phi1 >> phi2 >> zeta >> R >> inputEnergy) {
            if (std::abs(zeta - cfg.zeta) > cfg.zetaTolerance) continue;
            const int p1 = static_cast<int>(std::lround(phi1));
            const int p2 = static_cast<int>(std::lround(phi2));
            if (
                std::abs(phi1 - static_cast<T>(p1)) > T{1e-6} ||
                std::abs(phi2 - static_cast<T>(p2)) > T{1e-6}
            ) {
                throw std::runtime_error(
                    "TabularDFT expects integer-degree phi1/phi2 samples"
                );
            }
            const T bindingEnergy =
                cfg.inputEnergyIsBinding
                ? inputEnergy
                : inputEnergy - T{2} * cfg.isolatedHelixEnergyEV;
            m_rawCurves[{
                positiveModulo(p1, 360),
                positiveModulo(p2, 360)
            }].points.push_back({
                R / cfg.L0,
                bindingEnergy / cfg.E0
            });
            ++accepted;
        }
        if (accepted == 0 || m_rawCurves.empty()) {
            throw std::runtime_error(
                "No rows found at requested zeta in " + filename
            );
        }
        for (auto& [key, raw] : m_rawCurves) {
            (void)key;
            auto& curve = raw.points;
            std::sort(
                curve.begin(), curve.end(),
                [](const auto& a, const auto& b) { return a.r < b.r; }
            );
            m_maxRawRadius = std::max(m_maxRawRadius, curve.back().r);
            if (curve.size() < 2) {
                throw std::runtime_error(
                    "Angular node has fewer than two R samples"
                );
            }
            if (cfg.extrapolateTail) {
                if (m_tailModel == TailModel::Morse) {
                    raw.morseValid = fitMorseTail(
                        curve, m_tailPoints,
                        raw.tailD, raw.tailRe, raw.tailAlpha);
                }
                if (!raw.morseValid) {
                    raw.tailCoefficient =
                        fitTailCoefficient(curve, m_tailPoints);
                }
            }
            if (cfg.radialInterpolation != RadialInterpolation::Linear) {
                raw.tangents = computeTangents(
                    curve, cfg.radialInterpolation);
            }
        }
    }
    // --------------------------------------------------------
    // Screw expansion:
    //
    // phi1' = phi1 + delta
    // phi2' = phi2 + screwDirection * delta
    // delta = 0, step, 2*step, ... < 360
    //
    // Multiple raw nodes mapping to the same expanded node are kept and
    // averaged later, matching the Python groupby(...).mean() behavior.
    // --------------------------------------------------------
    void buildScrewCoverage() {
        const int nShifts = 360 / m_screwStepDeg;
        for (const auto& [rawKey, raw] : m_rawCurves) {
            (void)raw;
            for (int k = 0; k < nShifts; ++k) {
                const int delta = k * m_screwStepDeg;
                const int p1 =
                    positiveModulo(rawKey.phi1 + delta, 360);
                const int p2 =
                    positiveModulo(
                        rawKey.phi2 + m_screwDirection * delta,
                        360
                    );
                auto& contributors =
                    m_expandedToRaw[angularIndex(p1, p2)];
                if (
                    std::find(
                        contributors.begin(),
                        contributors.end(),
                        rawKey
                    ) == contributors.end()
                ) {
                    contributors.push_back(rawKey);
                }
            }
        }
        m_missingAngularNodes = static_cast<std::size_t>(
            std::count_if(
                m_expandedToRaw.begin(),
                m_expandedToRaw.end(),
                [](const auto& x) { return x.empty(); }
            )
        );
    }
    // --------------------------------------------------------
    // Radial interpolation at one raw angular node.
    // Returns {U, dU/dr}.
    //
    // Below the first R:
    //   exponential repulsive continuation if the first slope is negative.
    //
    // Inside the table:
    //   linear interpolation.
    //
    // Beyond the final R:
    //   U = 0 and dU/dr = 0, or, when extrapolation is enabled,
    //   a -C/r^6 or Morse continuation fitted to the outermost
    //   samples (see fitTailCoefficient/fitMorseTail).
    // --------------------------------------------------------
    std::pair<T, T> evaluateRawCurve(
        const RawCurve& raw,
        T r
    ) const {
        const RadialCurve<T>& curve = raw.points;
        if (r <= curve.front().r) {
            const auto& a = curve[0];
            const auto& b = curve[1];
            const T dr = b.r - a.r;
            if (std::abs(dr) <= std::numeric_limits<T>::epsilon()) {
                return {a.energy, T{0}};
            }
            const T slope = (b.energy - a.energy) / dr;
            if (slope < T{0}) {
                const T beta = T{12};
                const T x = a.r - r;
                const T amplitude = -slope / beta;
                const T expTerm = std::exp(beta * x);
                return {
                    a.energy + amplitude * (expTerm - T{1}),
                    slope * expTerm
                };
            }
            return {
                a.energy + slope * (r - a.r),
                slope
            };
        }
        if (r >= curve.back().r) {
            return evaluateTail(raw, r);
        }
        const auto upper = std::upper_bound(
            curve.begin(), curve.end(), r,
            [](T value, const RadialPoint<T>& p) {
                return value < p.r;
            }
        );
        const std::size_t i1 = static_cast<std::size_t>(
            std::distance(curve.begin(), upper)
        );
        const auto& a = curve[i1 - 1];
        const auto& b = curve[i1];
        const T dr = b.r - a.r;
        if (std::abs(dr) <= std::numeric_limits<T>::epsilon()) {
            return {a.energy, T{0}};
        }
        const T slope = (b.energy - a.energy) / dr;
        if (m_radial == RadialInterpolation::Linear) {
            return {
                a.energy + slope * (r - a.r),
                slope
            };
        }
        return evaluateHermite(raw, i1 - 1, r);
    }
    // --------------------------------------------------------
    // Least-squares amplitude of U = -C/r^6 through the k outermost
    // samples: minimises sum_i (U_i + C r_i^-6)^2.
    // --------------------------------------------------------
    static T fitTailCoefficient(
        const RadialCurve<T>& curve,
        int k
    ) {
        const int n = std::min<int>(
            k, static_cast<int>(curve.size())
        );
        T numerator = T{0};
        T denominator = T{0};
        for (int i = 0; i < n; ++i) {
            const auto& point = curve[curve.size() - 1 - i];
            const T inv = T{1} / point.r;
            const T inv3 = inv * inv * inv;
            const T inv6 = inv3 * inv3;
            numerator += point.energy * inv6;
            denominator += inv6 * inv6;
        }
        if (!(denominator > T{0})) return T{0};
        return -numerator / denominator;
    }
    // --------------------------------------------------------
    // Morse continuation fitted to the k outermost samples:
    //   U(r) = D (e^{-2 a (r - re)} - 2 e^{-a (r - re)})
    // re is fixed at the minimum of the tabulated curve, so D and a
    // are not degenerate; for a given a the model is linear in D, so
    // a comes from a coarse log scan plus a golden-section refinement.
    // Returns false when the curve has no interior minimum; the caller
    // then falls back to the power-six tail.
    // --------------------------------------------------------
    static bool fitMorseTail(
        const RadialCurve<T>& curve,
        int k,
        T& D,
        T& re,
        T& alpha
    ) {
        if (curve.size() < 4) return false;

        std::size_t imin = 0;
        for (std::size_t i = 1; i < curve.size(); ++i) {
            if (curve[i].energy < curve[imin].energy) imin = i;
        }
        if (imin == 0 || imin + 1 >= curve.size()) return false;

        const auto& a = curve[imin - 1];
        const auto& b = curve[imin];
        const auto& c = curve[imin + 1];
        re = b.r;
        const T denom = (a.r - b.r) * (a.r - c.r) * (b.r - c.r);
        if (std::abs(denom) > std::numeric_limits<T>::epsilon()) {
            const T num =
                (a.r * a.r) * (b.energy - c.energy)
                + (b.r * b.r) * (c.energy - a.energy)
                + (c.r * c.r) * (a.energy - b.energy);
            const T candidate = T{0.5} * num / denom;
            if (candidate > a.r && candidate < c.r) re = candidate;
        }

        const int n = std::min<int>(k, static_cast<int>(curve.size()));
        const std::size_t first =
            curve.size() - static_cast<std::size_t>(n);

        const auto fitAmplitude =
            [&](T al, T& amplitude, T& residual) {
                T num = T{0}, den = T{0};
                for (std::size_t i = first; i < curve.size(); ++i) {
                    const T z = std::exp(-al * (curve[i].r - re));
                    const T f = z * z - T{2} * z;
                    num += f * curve[i].energy;
                    den += f * f;
                }
                if (!(den > T{0})) {
                    amplitude = T{0};
                    residual = std::numeric_limits<T>::max();
                    return;
                }
                amplitude = num / den;
                residual = T{0};
                for (std::size_t i = first; i < curve.size(); ++i) {
                    const T z = std::exp(-al * (curve[i].r - re));
                    const T f = z * z - T{2} * z;
                    const T d = amplitude * f - curve[i].energy;
                    residual += d * d;
                }
            };

        constexpr int gridPoints = 240;
        const T lo = std::log(T{0.2});
        const T hi = std::log(T{60});
        T bestAl = T{0}, bestD = T{0};
        T bestRes = std::numeric_limits<T>::max();
        int bestIndex = -1;
        for (int i = 0; i < gridPoints; ++i) {
            const T al = std::exp(
                lo + (hi - lo) * static_cast<T>(i) /
                static_cast<T>(gridPoints - 1));
            T amplitude, residual;
            fitAmplitude(al, amplitude, residual);
            if (residual < bestRes) {
                bestRes = residual;
                bestAl = al;
                bestD = amplitude;
                bestIndex = i;
            }
        }
        if (bestIndex < 0) return false;

        const T step = (hi - lo) / static_cast<T>(gridPoints - 1);
        T left = std::exp(lo + step * std::max(0, bestIndex - 1));
        T right = std::exp(
            lo + step * std::min(gridPoints - 1, bestIndex + 1));
        const T golden = (std::sqrt(T{5}) - T{1}) / T{2};
        for (int it = 0; it < 48; ++it) {
            const T m1 = right - golden * (right - left);
            const T m2 = left + golden * (right - left);
            T a1, r1, a2, r2;
            fitAmplitude(m1, a1, r1);
            fitAmplitude(m2, a2, r2);
            if (r1 < r2) {
                right = m2;
                if (r1 < bestRes) { bestRes = r1; bestAl = m1; bestD = a1; }
            } else {
                left = m1;
                if (r2 < bestRes) { bestRes = r2; bestAl = m2; bestD = a2; }
            }
        }

        if (!std::isfinite(bestD) || !std::isfinite(bestAl) ||
            !(bestD > T{0}) || !(bestAl > T{0})) {
            return false;
        }
        D = bestD;
        alpha = bestAl;
        return true;
    }
    // --------------------------------------------------------
    // Continuation beyond the table. Power6:
    //   U(r)    = -C r^-6
    //   dU/dr   =  6 C r^-7
    // Morse (when fitted):
    //   U(r)    = D (z^2 - 2 z),  z = e^{-a (r - re)}
    //   dU/dr   = 2 a D z (1 - z)
    // --------------------------------------------------------
    std::pair<T, T> evaluateTail(
        const RawCurve& raw,
        T r
    ) const {
        if (!m_extrapolateTail) return {T{0}, T{0}};
        if (m_tailModel == TailModel::Morse && raw.morseValid) {
            const T z = std::exp(-raw.tailAlpha * (r - raw.tailRe));
            return {
                raw.tailD * (z * z - T{2} * z),
                T{2} * raw.tailAlpha * raw.tailD * z * (T{1} - z)
            };
        }
        if (raw.tailCoefficient == T{0}) {
            return {T{0}, T{0}};
        }
        const T inv = T{1} / r;
        const T inv3 = inv * inv * inv;
        const T c6 = raw.tailCoefficient * inv3 * inv3;  // C r^-6
        return {-c6, T{6} * c6 * inv};
    }
    // --------------------------------------------------------
    // Catmull-Rom weights and their derivatives for t in [0,1)
    // (nodes at -1, 0, 1, 2 relative to floor(t)).
    // --------------------------------------------------------
    static void catmullRomWeights(T t, T w[4], T dw[4]) {
        const T t2 = t * t;
        const T t3 = t2 * t;
        w[0] = T{-0.5} * t + t2 - T{0.5} * t3;
        w[1] = T{1} - T{2.5} * t2 + T{1.5} * t3;
        w[2] = T{0.5} * t + T{2} * t2 - T{1.5} * t3;
        w[3] = T{-0.5} * t2 + T{0.5} * t3;
        dw[0] = T{-0.5} + T{2} * t - T{1.5} * t2;
        dw[1] = T{-5} * t + T{4.5} * t2;
        dw[2] = T{0.5} + T{4} * t - T{4.5} * t2;
        dw[3] = -t + T{1.5} * t2;
    }
    // --------------------------------------------------------
    // Node tangents of a radial curve.
    //
    //   Cubic: centred finite differences (non-monotone).
    //   Pchip: Fritsch-Carlson monotone slopes.
    // --------------------------------------------------------
    static std::vector<T> computeTangents(
        const RadialCurve<T>& curve,
        RadialInterpolation kind
    ) {
        const std::size_t n = curve.size();
        std::vector<T> m(n, T{0});
        if (n < 2) return m;

        std::vector<T> h(n - 1), delta(n - 1);
        for (std::size_t i = 0; i + 1 < n; ++i) {
            h[i] = curve[i + 1].r - curve[i].r;
            delta[i] = (curve[i + 1].energy - curve[i].energy) / h[i];
        }

        if (n == 2 || kind == RadialInterpolation::Cubic) {
            m[0] = delta[0];
            m[n - 1] = delta[n - 2];
            for (std::size_t i = 1; i + 1 < n; ++i) {
                m[i] = (curve[i + 1].energy - curve[i - 1].energy) /
                       (curve[i + 1].r - curve[i - 1].r);
            }
            return m;
        }

        // Pchip endpoints (SciPy-compatible one-sided formula).
        const auto endpoint = [](T h0, T h1, T d0, T d1) {
            T mi = ((T{2} * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
            if (mi * d0 <= T{0}) return T{0};
            if (d0 * d1 < T{0} && std::abs(mi) > T{3} * std::abs(d0)) {
                return T{3} * d0;
            }
            return mi;
        };
        m[0] = endpoint(h[0], h[1], delta[0], delta[1]);
        m[n - 1] = endpoint(
            h[n - 2], h[n - 3], delta[n - 2], delta[n - 3]);

        for (std::size_t i = 1; i + 1 < n; ++i) {
            if (delta[i - 1] * delta[i] <= T{0}) {
                m[i] = T{0};
                continue;
            }
            const T w1 = T{2} * h[i] + h[i - 1];
            const T w2 = h[i] + T{2} * h[i - 1];
            m[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
        }
        return m;
    }
    // --------------------------------------------------------
    // Cubic Hermite evaluation on [points[i], points[i+1]].
    // --------------------------------------------------------
    std::pair<T, T> evaluateHermite(
        const RawCurve& raw,
        std::size_t i,
        T r
    ) const {
        const auto& a = raw.points[i];
        const auto& b = raw.points[i + 1];
        const T h = b.r - a.r;
        const T t = (r - a.r) / h;
        const T t2 = t * t;
        const T t3 = t2 * t;
        const T m0 = raw.tangents[i];
        const T m1 = raw.tangents[i + 1];

        const T h00 = T{2} * t3 - T{3} * t2 + T{1};
        const T h10 = t3 - T{2} * t2 + t;
        const T h01 = T{-2} * t3 + T{3} * t2;
        const T h11 = t3 - t2;
        const T energy =
            h00 * a.energy + h10 * h * m0 + h01 * b.energy + h11 * h * m1;

        const T dh00 = T{6} * t2 - T{6} * t;
        const T dh10 = T{3} * t2 - T{4} * t + T{1};
        const T dh01 = T{-6} * t2 + T{6} * t;
        const T dh11 = T{3} * t2 - T{2} * t;
        const T dUdr =
            (dh00 * a.energy + dh10 * h * m0 + dh01 * b.energy +
             dh11 * h * m1) / h;
        return {energy, dUdr};
    }
    // --------------------------------------------------------
    // Evaluate one integer angular node after screw expansion.
    // If several raw nodes map here, average their radial curves.
    // --------------------------------------------------------
    std::pair<T, T> evaluateAngularNode(
        int phi1,
        int phi2,
        T r
    ) const {
        const auto& contributors =
            m_expandedToRaw[angularIndex(phi1, phi2)];
        if (contributors.empty()) {
            throw std::runtime_error(
                "TabularDFT reached an uncovered angular node"
            );
        }
        T energy = T{0};
        T dUdr = T{0};
        for (const auto& rawKey : contributors) {
            const auto [e, de] =
                evaluateRawCurve(m_rawCurves.at(rawKey), r);
            energy += e;
            dUdr += de;
        }
        const T norm =
            T{1} / static_cast<T>(contributors.size());
        return {energy * norm, dUdr * norm};
    }
};
// ============================================================
// Potential: owns EP, EA, OP and OA reference tables
// ============================================================
template<typename T>
class TabularDFTPotential {
public:
    explicit TabularDFTPotential(
        const std::string& referenceDirectory
    )
        : TabularDFTPotential(
            referenceDirectory,
            defaultTabularDFTConfig<T>()
        )
    {}

    TabularDFTPotential(
        const std::string& referenceDirectory,
        const TabularDFTConfig<T>& cfg
    )
        : m_cutoff(cfg.cutoff),
          m_tables{
              makeTable(referenceDirectory, RefInteractionType::EP, cfg),
              makeTable(referenceDirectory, RefInteractionType::EA, cfg),
              makeTable(referenceDirectory, RefInteractionType::OP, cfg),
              makeTable(referenceDirectory, RefInteractionType::OA, cfg)
          }
    {
        std::cerr
            << "TabularDFT reduced units: E0=" << cfg.E0
            << " eV, L0=" << cfg.L0
            << " Angstrom, cutoff*=" << m_cutoff << '\n';
        std::cerr
            << "TabularDFT angular coverage missing nodes: "
            << "EP=" << table(RefInteractionType::EP).missingAngularNodes() << ", "
            << "EA=" << table(RefInteractionType::EA).missingAngularNodes() << ", "
            << "OP=" << table(RefInteractionType::OP).missingAngularNodes() << ", "
            << "OA=" << table(RefInteractionType::OA).missingAngularNodes() << '\n';
        std::cerr
            << "TabularDFT interpolation: angular="
            << angularInterpolationName(cfg.angularInterpolation)
            << ", radial="
            << radialInterpolationName(cfg.radialInterpolation) << '\n';
        if (cfg.extrapolateTail) {
            std::cerr
                << "TabularDFT tail extrapolation: "
                << tailModelName(cfg.tailModel)
                << " fitted to the " << cfg.extrapolationPoints
                << " outermost R samples\n";
        }
        if (cfg.energyShift) {
            std::cerr
                << "TabularDFT energy shift: U(r) - U(r_c), r_c*="
                << m_cutoff << '\n';
        }
        if (cfg.switchOn) {
            const T start = cfg.switchStart > T{0}
                ? cfg.switchStart : T{0.9} * cfg.cutoff;
            std::cerr
                << "TabularDFT quintic switch: [" << start
                << ", " << m_cutoff << "] reduced units\n";
        }
    }

public:
    T operator()(
        const ParticleOriented<T>& p1,
        const ParticleOriented<T>& p2,
        const Vec<T, 2>&,
        T r
    ) const {
        if (r <= T{0} || r > m_cutoff) return T{0};
        const auto type = getRefInteractionType(p1, p2);
        const bool swap = needsCanonicalSwap(type, p1, p2);
        return table(type)
            .evaluate(r,
                      swap ? p2.phi : p1.phi,
                      swap ? p1.phi : p2.phi)
            .energy;
    }
    std::pair<T, Vec<T, 3>> energyAndForces(
        const ParticleOriented<T>& p1,
        const ParticleOriented<T>& p2,
        const Vec<T, 2>& dr,
        T r
    ) const {
        if (r <= T{0} || r > m_cutoff) {
            return {T{0}, {{T{0}, T{0}, T{0}}}};
        }
        const auto type = getRefInteractionType(p1, p2);
        const bool swap = needsCanonicalSwap(type, p1, p2);
        const auto value =
            table(type)
                .evaluate(r,
                          swap ? p2.phi : p1.phi,
                          swap ? p1.phi : p2.phi);
        const T radialForce = -value.dUdr;
        const T fx = radialForce * dr[0] / r;
        const T fy = radialForce * dr[1] / r;
        // The force functor returns the generalized force acting on p2.
        const T torqueOn2 = swap ? -value.dUdPhi1 : -value.dUdPhi2;
        return {
            value.energy,
            {{fx, fy, torqueOn2}}
        };
    }
private:
    // The EA/OP/OA reference tables use an ordered angular convention and
    // are *not* exchange-symmetric (at r = 8.6 A the swapped evaluation
    // differs by 4-6 eV rms). The MD hands a pair in an arbitrary order,
    // so the arguments must be put into the table's canonical order.
    //
    // The table's order is the mirror of ChiMorse's: for EA it is the
    // -alignment particle that is phi1, for OP/OA the -handedness
    // particle. Evidence: evaluated in this order the tabulated EA, OP
    // and OA potentials reproduce the ChiMorse energies of the ChiMorse
    // crystals to 0.02-0.03 eV per particle, while the opposite order
    // gives +3.5 eV/particle for the EA crystal (ChiMorse: -2.48). EP is
    // exchange-symmetric (0.01 eV rms) and needs no swap.
    //
    // Without the swap the two force evaluations of a pair use two
    // different energies (F_i + F_j != 0) and calPotentialEnergy reports
    // the average of them.
    static bool needsCanonicalSwap(
        RefInteractionType type,
        const ParticleOriented<T>& p1,
        const ParticleOriented<T>& p2
    ) {
        switch (type) {
            case RefInteractionType::EA:
                return p1.alignment > p2.alignment;
            case RefInteractionType::OP:
            case RefInteractionType::OA:
                return p1.handedness > p2.handedness;
            case RefInteractionType::EP:
                return false;
        }
        return false;
    }
    T m_cutoff;
    std::array<ScrewPeriodicReferenceTable<T>, 4> m_tables;

    const ScrewPeriodicReferenceTable<T>& table(
        RefInteractionType type
    ) const {
        return m_tables[static_cast<std::size_t>(type)];
    }
    static ScrewPeriodicReferenceTable<T> makeTable(
        const std::string& directory,
        RefInteractionType type,
        const TabularDFTConfig<T>& cfg
    ) {
        std::string filename = directory;
        if (!filename.empty() && filename.back() != '/') filename += '/';
        filename += interactionFilename(type);
        return ScrewPeriodicReferenceTable<T>(
            filename,
            cfg,
            inferScrewDirection(type)
        );
    }
};
// ============================================================
// Force wrapper
// ============================================================
template<typename TParticle, typename T = typename TParticle::value_type>
class TabularDFTForce {
public:
    using value_type = T;
    explicit TabularDFTForce(
        const std::string& referenceDirectory
    )
        : m_potential(referenceDirectory)
    {}

    TabularDFTForce(
        const std::string& referenceDirectory,
        const TabularDFTConfig<T>& cfg
    )
        : m_potential(referenceDirectory, cfg)
    {}
    Vec<T, 3> operator()(
        const TParticle& p1,
        const TParticle& p2,
        const Vec<T, 2>& dr,
        T r
    ) const {
        return m_potential.energyAndForces(p1, p2, dr, r).second;
    }
private:
    TabularDFTPotential<T> m_potential;
};
// ============================================================
// Factory for chiSurfMD
// ============================================================

template<typename Particle, typename SFINAE = void>
struct TabularDFT;

// ------------------------------------------------------------
template<typename T>
struct TabularDFT<ParticleOriented<T>> {
    static void initProgramOptions(
        po::options_description& desc
    ) {
        desc.add_options()
            (
                "dataReferenceDir",
                po::value<std::string>()->required(),
                "directory containing E_all_EP/EA/OP/OA.dat"
            )
            (
                "E0",
                po::value<T>()->default_value(T{0.4}),
                "reference energy in eV"
            )
            (
                "L0",
                po::value<T>()->default_value(T{7.0}),
                "reference length in Angstrom"
            )
            (
                "tabularExtrapolate",
                po::bool_switch()->default_value(false),
                "continue the table beyond its last R (see tabularTailModel)"
            )
            (
                "tabularTailModel",
                po::value<std::string>()->default_value("power6"),
                "tail model: power6 (-C/r^6) or morse (fit to the outermost R samples)"
            )
            (
                "tabularExtrapolationPoints",
                po::value<int>()->default_value(4),
                "outermost R samples used for the tail fit"
            )
            (
                "tabularAngularInterpolation",
                po::value<std::string>()->default_value("bilinear"),
                "bilinear or bicubic"
            )
            (
                "tabularRadialInterpolation",
                po::value<std::string>()->default_value("linear"),
                "linear, pchip or cubic"
            );
    }

    // --------------------------------------------------------
    static TabularDFTConfig<T> config(
        const po::variables_map& vm
    ) {
        TabularDFTConfig<T> cfg = defaultTabularDFTConfig<T>();
        if (vm.count("E0") > 0) cfg.E0 = vm["E0"].as<T>();
        if (vm.count("L0") > 0) cfg.L0 = vm["L0"].as<T>();
        if (vm.count("cutoff") > 0) {
            const T cutoffAngstrom = vm["cutoff"].as<T>();
            cfg.cutoff = cutoffAngstrom / cfg.L0;
        }
        cfg.extrapolateTail = vm["tabularExtrapolate"].as<bool>();
        cfg.tailModel =
            parseTailModel(vm["tabularTailModel"].as<std::string>());
        cfg.extrapolationPoints =
            vm["tabularExtrapolationPoints"].as<int>();
        // --energyShift / --switch / --switchStart are global MD options
        // (shared with ChiMorse); tools may not define them.
        if (vm.count("energyShift") > 0) {
            cfg.energyShift = vm["energyShift"].as<bool>();
        }
        if (vm.count("switch") > 0) {
            cfg.switchOn = vm["switch"].as<bool>();
        }
        if (vm.count("switchStart") > 0) {
            const T start = vm["switchStart"].as<T>();
            cfg.switchStart = start > T{0} ? start / cfg.L0 : T{-1};
        }
        cfg.angularInterpolation = parseAngularInterpolation(
            vm["tabularAngularInterpolation"].as<std::string>());
        cfg.radialInterpolation = parseRadialInterpolation(
            vm["tabularRadialInterpolation"].as<std::string>());
        return cfg;
    }

    // --------------------------------------------------------
    static auto force(
        const po::variables_map& vm
    ) {
        return TabularDFTForce<ParticleOriented<T>>(
            vm["dataReferenceDir"].as<std::string>(),
            config(vm)
        );
    }

    // --------------------------------------------------------
    static auto potential(
        const po::variables_map& vm
    ) {
        return TabularDFTPotential<T>(
            vm["dataReferenceDir"].as<std::string>(),
            config(vm)
        );
    }

    using ForceType =
        TabularDFTForce<ParticleOriented<T>>;
};
