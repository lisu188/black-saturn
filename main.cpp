#include <cstdint>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <limits>
#include <string>
#include <vector>

namespace gr {

using Vec4 = std::array<double, 4>;
using State = std::array<double, 7>;

enum class Status { Active, CentralHorizon, RingHorizon, AxisLimit, Outside, Invalid, StepLimit };

struct MetricSample {
    std::array<double, 9> cov{};
    std::array<double, 9> inv{};
    std::array<double, 9> drInv{};
    std::array<double, 9> dzInv{};
    double f = 0;
    double invF = 0;
    double drInvF = 0;
    double dzInvF = 0;
    bool valid = false;
};

struct Domain {
    Status status = Status::Active;
    double margin = 1;
    Status nearest = Status::AxisLimit;
};

struct Options {
    double rtol = 2e-12;
    double atol = 2e-14;
    double maxStep = 0.035;
    double traceInterval = 0.025;
    double constraintLimit = 1e-3;
    std::size_t stepBudget = 30000;
};

struct Initial {
    std::string name = "Cząstka";
    double rho = 1;
    double z = 0;
    Vec4 localVelocity{};
    bool photon = false;
    double photonEnergy = 1;
    double psi = 0;
    double phi = 0;
};

struct TracePoint {
    State y{};
    double affine = 0;
    double constraint = 0;
};

struct Particle {
    std::string name;
    State y{};
    double affine = 0;
    double E = 0;
    double Lpsi = 0;
    double Lphi = 0;
    double kappa = 1;
    double constraintScale = 1;
    double maxConstraint = 0;
    double maxNormalizedConstraint = 0;
    double suggestedStep = 0.01;
    double lastTrace = 0;
    double initialLocalSpeed = 0;
    Status status = Status::Active;
    std::string reason;
    std::deque<TracePoint> trail;
    std::size_t accepted = 0;
    std::size_t rejected = 0;
};

struct Diagnostics {
    double H = 0;
    double constraint = 0;
    double normalizedConstraint = 0;
    double E = 0;
    double Lpsi = 0;
    double Lphi = 0;
    double energyConsistency = 0;
    double angularConsistency = 0;
    double localSpeed = 0;
    double localEnergy = 0;
    double lapse = 0;
    double dtDlambda = 0;
    double dpsiDlambda = 0;
    double dphiDlambda = 0;
    bool finite = false;
};

inline const char* statusName(Status status) {
    switch (status) {
        case Status::Active: return "active";
        case Status::CentralHorizon: return "near-central-horizon";
        case Status::RingHorizon: return "near-ring-horizon";
        case Status::AxisLimit: return "axis-chart-limit";
        case Status::Outside: return "outside-domain";
        case Status::Invalid: return "invalid";
        case Status::StepLimit: return "step-limit";
    }
    return "invalid";
}

inline const char* statusLabel(Status status) {
    switch (status) {
        case Status::Active: return "geodezyjna";
        case Status::CentralHorizon: return "blisko horyzontu centrum";
        case Status::RingHorizon: return "blisko horyzontu pierścienia";
        case Status::AxisLimit: return "granica współrzędnych osi";
        case Status::Outside: return "poza domeną obliczeń";
        case Status::Invalid: return "błąd danych lub metryki";
        case Status::StepLimit: return "limit kroków";
    }
    return "błąd";
}

inline void setReason(Particle& p) {
    switch (p.status) {
        case Status::Active: p.reason.clear(); break;
        case Status::CentralHorizon: p.reason = "Zatrzymano całkowanie przy małym rho nad prętem horyzontu centralnego; nie obliczano wnętrza."; break;
        case Status::RingHorizon: p.reason = "Zatrzymano całkowanie przy małym rho nad prętem horyzontu pierścienia; nie obliczano wnętrza."; break;
        case Status::AxisLimit: p.reason = "Osiągnięto granicę używanej mapy współrzędnych przy osi. To nie jest przechwycenie przez horyzont."; break;
        case Status::Outside: p.reason = "Osiągnięto zewnętrzną granicę obliczeń; to nie jest dowód ucieczki do nieskończoności."; break;
        case Status::Invalid: if (p.reason.empty()) p.reason = "Nieprawidłowe dane, metryka lub naruszenie warunku geodezyjnej."; break;
        case Status::StepLimit: p.reason = "Przekroczono limit kroków dla jednego wywołania całkowania."; break;
    }
}

inline bool finiteState(const State& y) {
    return std::all_of(y.begin(), y.end(), [](double v) { return std::isfinite(v); });
}

inline bool usableMetric(const MetricSample& m) {
    return m.valid && m.invF > 0 && m.f > 0 && m.inv[0] < 0 &&
        std::all_of(m.inv.begin(), m.inv.end(), [](double v) { return std::isfinite(v); }) &&
        std::all_of(m.cov.begin(), m.cov.end(), [](double v) { return std::isfinite(v); }) &&
        std::all_of(m.drInv.begin(), m.drInv.end(), [](double v) { return std::isfinite(v); }) &&
        std::all_of(m.dzInv.begin(), m.dzInv.end(), [](double v) { return std::isfinite(v); }) &&
        std::isfinite(m.drInvF) && std::isfinite(m.dzInvF);
}

inline std::array<double, 3> covariantConstants(const Particle& p) { return {-p.E, p.Lpsi, p.Lphi}; }

inline double quadratic(const std::array<double, 9>& matrix, const std::array<double, 3>& p) {
    long double sum = 0;
    for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j)
        sum += static_cast<long double>(matrix[3 * i + j]) * p[i] * p[j];
    return static_cast<double>(sum);
}

inline double hamiltonian(const State& y, const Particle& p, const MetricSample& m) {
    return .5 * (m.invF * (y[2] * y[2] + y[3] * y[3]) + quadratic(m.inv, covariantConstants(p)));
}

inline double normalizationScale(const State& y, const Particle& p, const MetricSample& m) {
    const auto c = covariantConstants(p);
    double sum = m.invF * (y[2] * y[2] + y[3] * y[3]);
    for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j)
        sum += std::abs(m.inv[3 * i + j] * c[i] * c[j]);
    return std::max({1.0, sum, p.kappa});
}

inline std::array<double, 5> velocity(const State& y, const Particle& p, const MetricSample& m) {
    const auto c = covariantConstants(p);
    std::array<double, 5> u{};
    u[1] = m.invF * y[2];
    u[2] = m.invF * y[3];
    for (std::size_t j = 0; j < 3; ++j) {
        u[0] += m.inv[j] * c[j];
        u[3] += m.inv[3 + j] * c[j];
        u[4] += m.inv[6 + j] * c[j];
    }
    return u;
}

template<class Metric>
Diagnostics diagnostics(const Particle& p, const Metric& metric) {
    Diagnostics d;
    d.E = p.E;
    d.Lpsi = p.Lpsi;
    d.Lphi = p.Lphi;
    const auto m = metric(p.y[0], p.y[1]);
    if (!usableMetric(m)) return d;
    const auto u = velocity(p.y, p, m);
    d.H = hamiltonian(p.y, p, m);
    d.constraint = std::abs(2 * d.H + p.kappa);
    d.normalizedConstraint = d.constraint / p.constraintScale;
    d.lapse = 1 / std::sqrt(-m.inv[0]);
    d.dtDlambda = u[0];
    d.dpsiDlambda = u[3];
    d.dphiDlambda = u[4];
    d.localEnergy = d.lapse * u[0];
    const double spatialNorm = m.invF * (p.y[2] * p.y[2] + p.y[3] * p.y[3]) +
        (m.inv[4] - m.inv[3] * m.inv[1] / m.inv[0]) * p.Lpsi * p.Lpsi +
        2 * (m.inv[5] - m.inv[3] * m.inv[2] / m.inv[0]) * p.Lpsi * p.Lphi +
        (m.inv[8] - m.inv[6] * m.inv[2] / m.inv[0]) * p.Lphi * p.Lphi;
    d.localSpeed = std::sqrt(std::max(0.0, spatialNorm)) / d.localEnergy;
    const std::array<double, 3> ua{u[0], u[3], u[4]};
    std::array<double, 3> reconstructed{};
    for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j)
        reconstructed[i] += m.cov[3 * i + j] * ua[j];
    d.energyConsistency = std::abs(reconstructed[0] + p.E) / std::max(1.0, std::abs(p.E));
    d.angularConsistency = std::max(std::abs(reconstructed[1] - p.Lpsi), std::abs(reconstructed[2] - p.Lphi)) /
        std::max({1.0, std::abs(p.Lpsi), std::abs(p.Lphi)});
    d.finite = std::isfinite(d.H) && std::isfinite(d.normalizedConstraint) && std::isfinite(d.localSpeed) && d.localEnergy > 0 && std::isfinite(d.dtDlambda);
    return d;
}

template<class Metric>
Particle initialParticle(const Initial& initial, const Metric& metric) {
    Particle p;
    p.name = initial.name;
    p.y = {initial.rho, initial.z, 0, 0, 0, initial.psi, initial.phi};
    p.kappa = initial.photon ? 0 : 1;
    double squaredSpeed = 0;
    for (const double v : initial.localVelocity) squaredSpeed += v * v;
    if (!finiteState(p.y) || !std::isfinite(squaredSpeed) || (!initial.photon && squaredSpeed >= 1) ||
        (initial.photon && (!(squaredSpeed > 0) || !(initial.photonEnergy > 0) || !std::isfinite(initial.photonEnergy)))) {
        p.status = Status::Invalid;
        p.reason = "Dla cząstki masywnej lokalna prędkość musi być mniejsza od c; foton wymaga skończonego niezerowego kierunku i dodatniej energii.";
        return p;
    }
    const auto domain = metric.classify(initial.rho, initial.z);
    if (domain.status == Status::Invalid || !(initial.rho > 0)) {
        p.status = Status::Invalid;
        p.reason = "Start wymaga rho > 0. Przy rho = 0 używana mapa jest osobliwa; wybierz dodatnie rho.";
        return p;
    }
    const auto m = metric(initial.rho, initial.z);
    if (!usableMetric(m) || !(m.cov[4] > 0)) {
        p.status = Status::Invalid;
        p.reason = "Nie można zbudować lokalnej ortonormalnej ramy obserwatora.";
        return p;
    }
    const double l00 = std::sqrt(m.cov[4]);
    const double l10 = m.cov[7] / l00;
    const double second = m.cov[8] - l10 * l10;
    if (!(second > 0)) {
        p.status = Status::Invalid;
        p.reason = "Część kątowa metryki nie jest dodatnio określona.";
        return p;
    }
    const double l11 = std::sqrt(second);
    Vec4 v = initial.localVelocity;
    if (initial.photon) for (double& value : v) value /= std::sqrt(squaredSpeed);
    const double localEnergy = initial.photon ? initial.photonEnergy : 1 / std::sqrt(1 - squaredSpeed);
    const double alpha = 1 / std::sqrt(-m.inv[0]);
    const double betaPsi = -m.inv[1] / m.inv[0];
    const double betaPhi = -m.inv[2] / m.inv[0];
    p.y[2] = localEnergy * std::sqrt(m.f) * v[0];
    p.y[3] = localEnergy * std::sqrt(m.f) * v[1];
    p.Lpsi = localEnergy * l00 * v[2];
    p.Lphi = localEnergy * (l10 * v[2] + l11 * v[3]);
    p.E = alpha * localEnergy - betaPsi * p.Lpsi - betaPhi * p.Lphi;
    p.initialLocalSpeed = initial.photon ? 1 : std::sqrt(squaredSpeed);
    p.constraintScale = normalizationScale(p.y, p, m);
    const auto d = diagnostics(p, metric);
    p.maxConstraint = d.constraint;
    p.maxNormalizedConstraint = d.normalizedConstraint;
    if (!d.finite || d.normalizedConstraint > 1e-8 || !(d.dtDlambda > 0)) {
        p.status = Status::Invalid;
        p.reason = "Warunki początkowe nie spełniają normalizacji i przyszłościowego kierunku geodezyjnej.";
    } else if (domain.status != Status::Active) {
        p.status = domain.status;
        setReason(p);
    }
    p.trail.push_back({p.y, 0, d.constraint});
    return p;
}

template<class Metric>
bool derivative(const State& y, const Particle& p, const Metric& metric, State& out) {
    if (!finiteState(y) || !(y[0] > 0)) return false;
    const auto m = metric(y[0], y[1]);
    if (!usableMetric(m)) return false;
    const auto c = covariantConstants(p);
    const double meridionalSquared = y[2] * y[2] + y[3] * y[3];
    const auto u = velocity(y, p, m);
    out = {u[1], u[2], -.5 * (m.drInvF * meridionalSquared + quadratic(m.drInv, c)),
        -.5 * (m.dzInvF * meridionalSquared + quadratic(m.dzInv, c)), u[0], u[3], u[4]};
    return finiteState(out) && out[4] > 0;
}

template<class Metric>
bool dopriTrial(const State& y, const Particle& p, double h, const Metric& metric, const Options& options, State& result, double& error) {
    static constexpr double c[7][7] = {
        {0}, {1.0 / 5}, {3.0 / 40, 9.0 / 40},
        {44.0 / 45, -56.0 / 15, 32.0 / 9},
        {19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729},
        {9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656},
        {35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84}
    };
    static constexpr double lower[7] = {5179.0 / 57600, 0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100, 1.0 / 40};
    std::array<State, 7> k{};
    if (!derivative(y, p, metric, k[0])) return false;
    for (std::size_t stage = 1; stage < 7; ++stage) {
        State trial = y;
        for (std::size_t i = 0; i < 7; ++i) for (std::size_t j = 0; j < stage; ++j) trial[i] += h * c[stage][j] * k[j][i];
        if (!derivative(trial, p, metric, k[stage])) return false;
        if (stage == 6) result = trial;
    }
    error = 0;
    for (std::size_t i = 0; i < 7; ++i) {
        double low = y[i];
        for (std::size_t j = 0; j < 7; ++j) low += h * lower[j] * k[j][i];
        const double scale = options.atol + options.rtol * std::max(std::abs(y[i]), std::abs(result[i]));
        error = std::max(error, std::abs(result[i] - low) / scale);
    }
    return finiteState(result) && std::isfinite(error);
}

inline void appendTrace(Particle& p, double constraint, const Options& options, bool force = false) {
    if (force || p.affine - p.lastTrace >= options.traceInterval) {
        p.trail.push_back({p.y, p.affine, constraint});
        p.lastTrace = p.affine;
        while (p.trail.size() > 6000) p.trail.pop_front();
    }
}

template<class Metric>
void advance(Particle& p, double deltaLambda, const Metric& metric, const Options& options = Options{}) {
    if (p.status != Status::Active) return;
    if (!std::isfinite(deltaLambda) || deltaLambda < 0 || !(options.rtol > 0) || !(options.atol > 0) || !(options.maxStep > 0)) {
        p.status = Status::Invalid;
        p.reason = "Nieprawidłowy krok parametru afinicznego lub tolerancje.";
        return;
    }
    if (deltaLambda == 0) return;
    const double target = p.affine + deltaLambda;
    if (!std::isfinite(target)) {
        p.status = Status::Invalid;
        p.reason = "Zakres parametru afinicznego przekracza zakres numeryczny.";
        return;
    }
    std::size_t budget = options.stepBudget;
    while (p.affine < target && p.status == Status::Active && budget > 0) {
        --budget;
        const auto domain = metric.classify(p.y[0], p.y[1]);
        const double coordScale = std::max({1.0, std::abs(p.y[0]), std::abs(p.y[1])});
        if (domain.status != Status::Active || domain.margin < 2e-11 * coordScale) {
            p.status = domain.status != Status::Active ? domain.status : domain.nearest;
            setReason(p);
            const auto d = diagnostics(p, metric);
            appendTrace(p, d.constraint, options, true);
            break;
        }
        State deriv{};
        if (!derivative(p.y, p, metric, deriv)) {
            p.status = Status::Invalid;
            p.reason = "Niepoprawna metryka lub pochodna geodezyjnej.";
            break;
        }
        const auto m = metric(p.y[0], p.y[1]);
        const double dInvF = m.drInvF * deriv[0] + m.dzInvF * deriv[1];
        const double accRho = dInvF * p.y[2] + m.invF * deriv[2];
        const double accZ = dInvF * p.y[3] + m.invF * deriv[3];
        const double rate = std::hypot(deriv[0], deriv[1]) + std::sqrt(std::hypot(accRho, accZ) * domain.margin);
        double h = std::min({target - p.affine, p.suggestedStep, options.maxStep});
        if (rate > 0) h = std::min(h, .25 * domain.margin / rate);
        if (!(h > 0) || p.affine + h == p.affine) {
            p.status = domain.margin < 1e-7 * coordScale ? domain.nearest : Status::Invalid;
            p.reason = "Osiągnięto granicę precyzji kroku w mapie Weyla.";
            if (p.status != Status::Invalid) setReason(p);
            appendTrace(p, diagnostics(p, metric).constraint, options, true);
            break;
        }
        State next{};
        double error = 0;
        const bool ok = dopriTrial(p.y, p, h, metric, options, next, error);
        if (!ok || error > 1) {
            p.suggestedStep = h * (ok ? std::clamp(.9 * std::pow(error, -.2), .1, .5) : .2);
            ++p.rejected;
            continue;
        }
        p.y = next;
        p.affine += h;
        ++p.accepted;
        p.suggestedStep = std::min(options.maxStep, h * (error > 1e-16 ? std::clamp(.9 * std::pow(error, -.2), .2, 5.0) : 5.0));
        const auto d = diagnostics(p, metric);
        if (!d.finite || d.normalizedConstraint > options.constraintLimit) {
            p.status = Status::Invalid;
            p.reason = "Naruszenie limitu normalizacji geodezyjnej lub niepoprawne wielkości lokalne.";
        }
        p.maxConstraint = std::max(p.maxConstraint, d.constraint);
        p.maxNormalizedConstraint = std::max(p.maxNormalizedConstraint, d.normalizedConstraint);
        appendTrace(p, d.constraint, options, p.status != Status::Active);
    }
    if (p.status == Status::Active && p.affine < target && budget == 0) {
        p.status = Status::StepLimit;
        setReason(p);
    }
}

}

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gr {

struct SaturnParameters {
    double k1 = 0.8;
    double k2 = 0.5;
    double k3 = 0.3;
    double L = 1.0;
    double rhoFloor = 1e-4;
    double outerRadius = 20.0;
    int rotationSign = 1;
};

namespace exact {

struct Dual {
    long double v = 0;
    long double r = 0;
    long double z = 0;
    Dual() = default;
    Dual(long double value, long double dr = 0, long double dz = 0) : v(value), r(dr), z(dz) {}
};

inline Dual operator+(Dual a, Dual b) { return {a.v+b.v,a.r+b.r,a.z+b.z}; }
inline Dual operator-(Dual a, Dual b) { return {a.v-b.v,a.r-b.r,a.z-b.z}; }
inline Dual operator-(Dual a) { return {-a.v,-a.r,-a.z}; }
inline Dual operator*(Dual a, Dual b) { return {a.v*b.v,a.r*b.v+a.v*b.r,a.z*b.v+a.v*b.z}; }
inline Dual operator/(Dual a, Dual b) {
    const long double inverse = 1/b.v;
    const long double value = a.v*inverse;
    return {value,(a.r-value*b.r)*inverse,(a.z-value*b.z)*inverse};
}
inline Dual square(Dual a) { return a*a; }
inline Dual root(Dual a) {
    const long double s = std::sqrt(a.v);
    return {s,a.r/(2*s),a.z/(2*s)};
}
inline bool finite(Dual a) { return std::isfinite(a.v)&&std::isfinite(a.r)&&std::isfinite(a.z); }


}

class SaturnMetric {
public:
    SaturnParameters params;
    std::array<long double,5> a{};
    long double c1=0,c2=0,cbar2=0,q=0,k=1;

    explicit SaturnMetric(SaturnParameters parameters = {}) : params(parameters) {
        const long double k1=params.k1,k2=params.k2,k3=params.k3,L=params.L;
        if (!(0<k3&&k3<k2&&k2<k1&&k1<1&&L>0&&params.rhoFloor>0&&params.outerRadius>0) || !std::isfinite(L) || !std::isfinite(params.rhoFloor) || !std::isfinite(params.outerRadius) || (params.rotationSign!=1&&params.rotationSign!=-1)) throw std::invalid_argument("Invalid balanced Black Saturn parameters");
        a={0,L*L,L*L*k1,L*L*k2,L*L*k3};
        cbar2=((k1-k2)/std::sqrt(k1*(1-k2)*(1-k3)*(k1-k3))-1)/k2;
        c1=params.rotationSign*L*std::sqrt(2*k1*k2/k3);
        c2=c1*(1-k2)*cbar2;
        q=c1*cbar2/(1+k2*cbar2);
        k=1/std::abs(1+k2*cbar2);
    }

    double omegaCentral() const {
        const long double k1=params.k1,k2=params.k2,k3=params.k3,b=cbar2;
        return static_cast<double>(params.rotationSign*(1+k2*b)/params.L*std::sqrt(k2*k3/(2*k1))*(k3*(1-k1)-k1*(1-k2)*(1-k3)*b)/(k3*(1-k1)+k1*k2*(1-k2)*(1-k3)*b*b));
    }

    double omegaRing() const {
        const long double k1=params.k1,k2=params.k2,k3=params.k3,b=cbar2;
        return static_cast<double>(params.rotationSign*(1+k2*b)/params.L*std::sqrt(k1*k3/(2*k2))*(k3-k2*(1-k3)*b)/(k3-k3*(k1-k2)*b+k1*k2*(1-k3)*b*b));
    }

    Status rodStatus(double z) const {
        if (z>=a[4]&&z<=a[3]) return Status::RingHorizon;
        if (z>=a[2]&&z<=a[1]) return Status::CentralHorizon;
        return Status::AxisLimit;
    }

    Domain classify(double rho,double z) const {
        if (!std::isfinite(rho)||!std::isfinite(z)||rho<0) return {Status::Invalid,0,Status::Invalid};
        const double inner=rho-params.rhoFloor;
        const double outside=.5*params.outerRadius*params.outerRadius-std::hypot(rho,z-static_cast<double>(a[1]));
        const Status nearest=inner<outside?rodStatus(z):Status::Outside;
        const double margin=std::min(inner,outside);
        if (inner<=0) return {rodStatus(z),margin,rodStatus(z)};
        if (outside<=0) return {Status::Outside,margin,Status::Outside};
        return {Status::Active,margin,nearest};
    }

    MetricSample operator()(double rhoValue,double zValue) const {
        MetricSample out;
        if (!(rhoValue>0)||!std::isfinite(rhoValue)||!std::isfinite(zValue)) return out;
        using exact::Dual;
        using exact::square;
        using exact::root;
        const Dual rho{rhoValue,1,0},z{zValue,0,1},r2=square(rho);
        std::array<Dual,5> R{},m{};
        for (int i=0;i<5;++i) {
            const Dual delta=z-a[i];
            R[i]=root(r2+square(delta));
            m[i]=delta.v>=0?r2/(R[i]+delta):R[i]-delta;
        }
        const auto difference=[&](int i,int j) { return (a[i]-a[j])*(m[i]+m[j])/(R[i]+R[j]); };
        const Dual m1=m[0],m2=m[1],m3=m[2],m4=m[3],m5=m[4];
        const Dual d13=difference(0,2),d24=difference(1,3),d12=difference(0,1),d15=difference(0,4);
        const auto pair=[&](int i,int j) { return r2+m[i]*m[j]; };
        const Dual P=square(pair(2,3))*pair(0,4)*pair(3,4);
        const Dual M0=m2*square(m5)*square(d13)*square(d24)*square(pair(0,1))*square(pair(0,3))*square(pair(1,2));
        const Dual M1=square(m1)*m2*m3*m4*m5*r2*square(d12)*square(d24)*square(d15)*square(pair(1,2));
        const Dual M2=m2*m3*m4*m5*r2*square(d12)*square(d13)*square(pair(0,3))*square(pair(1,4));
        const Dual M3=2*m1*m2*m3*m4*m5*d13*d15*d24*pair(0,0)*pair(1,1)*pair(0,3)*pair(1,2)*pair(1,4);
        const Dual M4=square(m1)*m2*square(m3)*square(m4)*square(d15)*square(pair(0,1))*square(pair(1,4));
        Dual F=m1*m5*square(d13)*square(d24)*pair(0,2)*pair(1,2)*pair(0,3)*pair(1,3)*pair(1,4)*pair(2,4);
        for (int i=0;i<5;++i) F=F*pair(i,i);
        const Dual Hx=(M0+c1*c1*M1+c2*c2*M2+c1*c2*M3+c1*c1*c2*c2*M4)/F;
        const Dual f=k*k*Hx*P;
        const Dual gx=r2*m4/(m3*m5),gy=m3*m5/m4;
        const Dual Hy=m3/m4*(M0*m1/m2-c1*c1*M1*r2/(m1*m2)-c2*c2*M2*m1*m2/r2+c1*c2*M3+c1*c1*c2*c2*M4*m2/m1)/F;
        const Dual omega=2*(c1*R[0]*root(M0*M1)-c2*R[1]*root(M0*M2)+c1*c1*c2*R[1]*root(M1*M4)-c1*c2*c2*R[0]*root(M2*M4))/(F*root(gx));
        const Dual gtt=-Hy/Hx,gtp=-(omega+q*Hy)/Hx;
        const Dual gpp0=m5*(M0*m2/m1-c1*c1*M1*m1*m2/r2-c2*c2*M2*r2/(m1*m2)+c1*c2*M3+c1*c1*c2*c2*M4*m1/m2)/(F*Hx);
        const Dual gpp=gpp0-2*q*omega/Hx-q*q*Hy/Hx;
        const std::array<Dual,9> cov{gtt,gtp,0,gtp,gpp,0,0,0,gx};
        const std::array<Dual,9> inv{-gpp/gy,gtp/gy,0,gtp/gy,-gtt/gy,0,0,0,1/gx};
        const Dual invf=1/f;
        bool valid=f.v>0&&gpp.v>0&&gx.v>0&&inv[0].v<0;
        for (int i=0;i<9;++i) {
            out.cov[i]=static_cast<double>(cov[i].v);
            out.inv[i]=static_cast<double>(inv[i].v);
            out.drInv[i]=static_cast<double>(inv[i].r);
            out.dzInv[i]=static_cast<double>(inv[i].z);
            valid=valid&&exact::finite(cov[i])&&exact::finite(inv[i]);
        }
        out.f=static_cast<double>(f.v);
        out.invF=static_cast<double>(invf.v);
        out.drInvF=static_cast<double>(invf.r);
        out.dzInvF=static_cast<double>(invf.z);
        valid=valid&&exact::finite(f)&&exact::finite(invf);
        for (double v:out.cov) valid=valid&&std::isfinite(v);
        for (double v:out.inv) valid=valid&&std::isfinite(v);
        for (double v:out.drInv) valid=valid&&std::isfinite(v);
        for (double v:out.dzInv) valid=valid&&std::isfinite(v);
        out.valid=valid&&std::isfinite(out.f)&&std::isfinite(out.invF)&&std::isfinite(out.drInvF)&&std::isfinite(out.dzInvF);
        return out;
    }
};

}

#include <string>
#include <vector>

namespace gr {

struct Scenario {
    std::string id;
    std::string title;
    std::string description;
    SaturnParameters params;
    std::vector<Initial> objects;
    double duration = 50;
    double extent = 4;
    std::string view = "xyz";
};

inline Initial photonDirection(std::string name, double angle) {
    return {std::move(name), 4, .4, {-std::cos(angle), 0, std::sin(angle), .15}, true};
}

inline std::vector<Scenario> scenarios() {
    SaturnParameters base;
    base.rhoFloor = 1e-3;
    const Initial stable{"Orbita stała", .36, .60, {0, 0, .3667051179204249, .7472190644323995}};
    auto stableMinus = stable;
    auto stablePlus = stable;
    stableMinus.name = "v psi −1%";
    stablePlus.name = "v psi +1%";
    stableMinus.localVelocity[2] *= .99;
    stablePlus.localVelocity[2] *= 1.01;
    const Initial unstable{"Orbita stała", 1, .6, {0, 0, .4239889299209809, .6103284506988647}};
    auto unstableMinus = unstable;
    auto unstablePlus = unstable;
    unstableMinus.name = "v psi −0,3%";
    unstablePlus.name = "v psi +0,3%";
    unstableMinus.localVelocity[2] *= .997;
    unstablePlus.localVelocity[2] *= 1.003;
    SaturnParameters reverse = base;
    reverse.rotationSign = -1;
    std::vector<Scenario> all;
    all.push_back({"stable-torus", "Stabilna orbita toroidalna", "Dokładna geodezyjna czasopodobna ze stałymi rho i z. Dwa dodatnie kierunki krzywizny potencjału efektywnego zapewniają lokalną stabilność.", base, {stable}, 80, 1.6});
    all.push_back({"stable-perturbed", "Orbita związana po zaburzeniu", "Referencyjna orbita oraz dwa zaburzenia lokalnej prędkości azymutalnej o ±1%. Cząstki oscylują wokół torusa.", base, {stable, stableMinus, stablePlus}, 100, 1.6});
    all.push_back({"unstable-torus", "Niestabilna orbita toroidalna", "Dokładna orbita stała ma jeden niestabilny kierunek. Zmiana lokalnej prędkości azymutalnej o ±0,3% rozdziela trajektorie.", base, {unstableMinus, unstable, unstablePlus}, 80, 2.4});
    all.push_back({"prograde-retrograde", "Zgodnie i przeciwnie do rotacji", "Przeciwne lokalne prędkości azymutalne w tej samej obracającej się geometrii. Energia, czas i tor nie są symetryczne.", base, {{"Zgodnie", 2, .5, {0, 0, .45, .12}}, {"Przeciwnie", 2, .5, {0, 0, -.45, .12}}}, 8, 2.5});
    all.push_back({"frame-dragging", "Wleczenie przy L psi = 0", "Cząstka zostaje zwolniona ze spoczynku lokalnego obserwatora ZAMO. L psi pozostaje zerowe, mimo zmiany kąta psi.", base, {{"L psi = 0", .6, .6, {0, 0, 0, 0}}}, 4, 1.8});
    all.push_back({"reversed-spin", "Odwrócony obrót źródeł", "Ten sam eksperyment ZAMO po odwróceniu kierunku rotacji całej metryki. Wleczenie zachodzi w przeciwnym kierunku.", reverse, {{"L psi = 0", .6, .6, {0, 0, 0, 0}}}, 4, 1.8});
    all.push_back({"two-horizons", "Zbliżenie do obu horyzontów", "Dwie masywne cząstki zbliżają się do różnych prętów horyzontów. Całkowanie kończy się przed granicą mapy Weyla.", base, {{"Do centrum", .15, .9, {-.2, 0, 0, 0}}, {"Do pierścienia", .15, .4, {-.2, 0, 0, 0}}}, 2, 1.5});
    all.push_back({"null-deflection", "Ugięcie torów światła", "Trzy geodezyjne zerowe o różnych kierunkach startowych. Każdy lokalny obserwator mierzy prędkość światła c.", base, {photonDirection("Foton A", .75), photonDirection("Foton B", .85), photonDirection("Foton C", .95)}, 35, 3.8});
    all.push_back({"null-critical", "Blisko granicy przechwycenia", "Dwa niemal jednakowe kierunki fotonów: parametr kąta 0,68724 oraz 0,68765 rad. Jeden tor zbliża się do pierścienia, drugi opuszcza domenę.", base, {photonDirection("0,68724 rad", .68724), photonDirection("0,68765 rad", .68765)}, 45, 3.6});
    all.push_back({"null-two-horizons", "Fotony i dwa horyzonty", "Różne kierunki startowe geodezyjnych zerowych prowadzą w pobliże horyzontu centralnego oraz pierścieniowego.", base, {photonDirection("Do centrum", .15), photonDirection("Do pierścienia", .55)}, 8, 3.6});
    all.push_back({"negative-energy", "Ujemna energia w ergoregionie", "Przyszłościowa cząstka o lokalnej prędkości 0,8 c może mieć ujemną energię Killinga E. Nie symulujemy procesu rozpadu ani pozyskiwania energii.", base, {{"E < 0", .05, .4, {0, 0, -.8, 0}}}, 3, 1.5});
    all.push_back({"axis-chart-limit", "Granica współrzędnych osi", "Ruch ku regularnej części osi kończy się na granicy użytej mapy. Status osi jest odróżniony od zbliżenia do horyzontu.", base, {{"Do osi", .2, 1.3, {-.6, 0, 0, 0}}}, 4, 1.5});
    all.push_back({"initial-boundary", "Start na granicy obliczeń", "Trzy położenia przy rho minimalnym: pręt centrum, pręt pierścienia i oś. To granice numeryczne, nie obliczone przejście przez horyzont.", base, {{"Centrum", base.rhoFloor, .9, {0, 0, 0, 0}}, {"Pierścień", base.rhoFloor, .4, {0, 0, 0, 0}}, {"Oś", base.rhoFloor, 1.3, {0, 0, 0, 0}}}, 1, 1.5});
    all.push_back({"far-field", "Ruch daleko od źródeł", "Geodezyjna czasopodobna zaczyna się dalej od obu horyzontów. W każdym kroku używana jest ta sama dokładna metryka OTW.", base, {{"Dalszy przelot", 12, 3, {.02, 0, .2, .2}}}, 100, 6});
    const double n = std::sqrt(1 + .15 * .15);
    const Vec4 direction{-std::cos(.85) / n, 0, std::sin(.85) / n, .15 / n};
    auto v95 = direction;
    auto v995 = direction;
    for (double& v : v95) v *= .95;
    for (double& v : v995) v *= .995;
    all.push_back({"relativistic-speed", "Masywne cząstki blisko c", "Start z prędkościami lokalnymi 0,95 c oraz 0,995 c. Parametrem każdej masywnej geodezyjnej jest jej własny czas, więc wspólna wartość tau nie oznacza wspólnego t.", base, {{"0,95 c", 4, .4, v95}, {"0,995 c", 4, .4, v995}}, 20, 3.8});
    return all;
}

}

#include <array>
#include <cmath>
#include <deque>
#include <string>
#include <vector>

namespace bs {

using Vec4 = gr::Vec4;
using Params = gr::SaturnParameters;
using Status = gr::Status;
using InitialCondition = gr::Initial;

inline double dot(const Vec4& a, const Vec4& b) {
    double result = 0;
    for (std::size_t i = 0; i < 4; ++i) result += a[i] * b[i];
    return result;
}

inline double norm(const Vec4& a) { return std::sqrt(dot(a, a)); }
inline bool finite(const Vec4& a) { return std::all_of(a.begin(), a.end(), [](double v) { return std::isfinite(v); }); }
inline const char* statusName(Status status) { return gr::statusName(status); }
inline const char* statusLabel(Status status) { return gr::statusLabel(status); }

struct Preset {
    std::string id, title, description;
    Params params;
    std::vector<InitialCondition> particles;
    double duration = 50;
    double extent = 4;
    std::string view = "xyz";
};

struct Particle {
    std::string name;
    gr::Particle geodesic;
    Vec4 q{};
    std::deque<Vec4> tail;
    double t = 0;
    Status status = Status::Active;
    double maxEnergyError = 0;
    double maxAngularError = 0;
    std::size_t accepted = 0, rejected = 0;
    double lastTailAffine = -1;
};

struct Diagnostics {
    double energy = 0;
    double constraint = 0;
    double relativeEnergyDrift = 0;
    double Lphi = 0, Lpsi = 0;
    double r = 0, speed = 0;
    double coordinateTime = 0, dtDlambda = 0;
    double rho = 0, z = 0;
    double lapse = 0;
    bool ergoregion = false;
    bool finite = false;
};

inline Vec4 coordinates(const gr::State& y, const Params& params) {
    const double Z = y[1] - params.L * params.L;
    const double d = std::hypot(y[0], Z);
    double u = 0, v = 0;
    if (Z >= 0) {
        v = std::sqrt(std::max(0.0, d + Z));
        u = v > 0 ? y[0] / v : 0;
    } else {
        u = std::sqrt(std::max(0.0, d - Z));
        v = u > 0 ? y[0] / u : 0;
    }
    return {u * std::cos(y[5]), u * std::sin(y[5]), v * std::cos(y[6]), v * std::sin(y[6])};
}

inline bool validParams(const Params& p) {
    try { const gr::SaturnMetric metric(p); (void)metric; return true; }
    catch (...) { return false; }
}

inline void sync(Particle& p, const Params& params) {
    p.name = p.geodesic.name;
    p.q = coordinates(p.geodesic.y, params);
    p.t = p.geodesic.affine;
    p.status = p.geodesic.status;
    p.maxEnergyError = p.geodesic.maxNormalizedConstraint;
    p.maxAngularError = p.geodesic.maxConstraint;
    p.accepted = p.geodesic.accepted;
    p.rejected = p.geodesic.rejected;
    for (const auto& point : p.geodesic.trail) {
        if (point.affine > p.lastTailAffine) {
            p.tail.push_back(coordinates(point.y, params));
            p.lastTailAffine = point.affine;
        }
    }
    if (p.tail.empty()) p.tail.push_back(p.q);
    while (p.tail.size() > 6000) p.tail.pop_front();
}

inline Diagnostics diagnostics(const Particle& p, const Params& params) {
    const gr::SaturnMetric metric(params);
    const auto d = gr::diagnostics(p.geodesic, metric);
    Diagnostics out;
    out.energy = p.geodesic.E;
    out.constraint = d.constraint;
    out.relativeEnergyDrift = d.normalizedConstraint;
    out.Lphi = p.geodesic.Lphi;
    out.Lpsi = p.geodesic.Lpsi;
    out.r = norm(p.q);
    out.speed = d.localSpeed;
    out.coordinateTime = p.geodesic.y[4];
    out.dtDlambda = d.dtDlambda;
    out.rho = p.geodesic.y[0];
    out.z = p.geodesic.y[1];
    out.lapse = d.lapse;
    out.finite = d.finite;
    const auto m = metric(out.rho, out.z);
    out.ergoregion = m.valid && m.cov[0] > 0;
    return out;
}

inline std::vector<Preset> presets() {
    std::vector<Preset> result;
    for (const auto& s : gr::scenarios()) result.push_back({s.id, s.title, s.description, s.params, s.objects, s.duration, s.extent, s.view});
    return result;
}

inline std::vector<Particle> initialStates(const Preset& scene, double initialScale = 1) {
    const gr::SaturnMetric metric(scene.params);
    std::vector<Particle> result;
    for (auto initial : scene.particles) {
        if (initial.photon) initial.photonEnergy *= initialScale;
        else for (double& value : initial.localVelocity) value *= initialScale;
        Particle p;
        p.geodesic = gr::initialParticle(initial, metric);
        sync(p, scene.params);
        result.push_back(std::move(p));
    }
    return result;
}

inline void step(Particle& p, double delta, const Params& params) {
    const gr::SaturnMetric metric(params);
    gr::advance(p.geodesic, delta, metric);
    sync(p, params);
}

}

#include <iostream>
#include <iomanip>

namespace grcheck {

struct TangherliniMetric {
    double mu = 0;
    double floor = 1e-5;
    double outer = 1e4;

    gr::Domain classify(double rho, double z) const {
        const auto boundary = mu > 0 && std::abs(z) <= mu / 4 ? gr::Status::CentralHorizon : gr::Status::AxisLimit;
        if (!(rho > floor)) return {boundary, rho - floor, boundary};
        const double distance = std::hypot(rho, z);
        if (distance >= outer) return {gr::Status::Outside, outer - distance, gr::Status::Outside};
        const double inner = rho - floor;
        return {gr::Status::Active, std::min(inner, outer - distance), inner < outer - distance ? boundary : gr::Status::Outside};
    }

    gr::MetricSample operator()(double rho, double z) const {
        gr::MetricSample m;
        if (!(rho > 0)) return m;
        const double a = mu / 4;
        const double rp = std::hypot(rho, z + a);
        const double rm = std::hypot(rho, z - a);
        const double u = rp + rm;
        const double ur = rho / rp + rho / rm;
        const double uz = (z + a) / rp + (z - a) / rm;
        const double c = 2 * z / u;
        const double cr = -2 * z * ur / (u * u);
        const double cz = 2 / u - 2 * z * uz / (u * u);
        const double r2 = u + 2 * a;
        const double f = (u - 2 * a) / (u + 2 * a);
        const double gp = .5 * r2 * (1 - c);
        const double gq = .5 * r2 * (1 + c);
        const double gpr = .5 * (ur * (1 - c) - r2 * cr);
        const double gpz = .5 * (uz * (1 - c) - r2 * cz);
        const double gqr = .5 * (ur * (1 + c) + r2 * cr);
        const double gqz = .5 * (uz * (1 + c) + r2 * cz);
        m.cov[0] = -f;
        m.cov[4] = gp;
        m.cov[8] = gq;
        m.inv[0] = -1 / f;
        m.inv[4] = 1 / gp;
        m.inv[8] = 1 / gq;
        m.drInv[0] = 4 * a * ur / ((u - 2 * a) * (u - 2 * a));
        m.dzInv[0] = 4 * a * uz / ((u - 2 * a) * (u - 2 * a));
        m.drInv[4] = -gpr / (gp * gp);
        m.dzInv[4] = -gpz / (gp * gp);
        m.drInv[8] = -gqr / (gq * gq);
        m.dzInv[8] = -gqz / (gq * gq);
        m.invF = 4 * rp * rm / r2;
        m.f = 1 / m.invF;
        m.drInvF = m.invF * (rho / (rp * rp) + rho / (rm * rm) - ur / r2);
        m.dzInvF = m.invF * ((z + a) / (rp * rp) + (z - a) / (rm * rm) - uz / r2);
        m.valid = true;
        return m;
    }

    double radius(const gr::State& y) const {
        return std::sqrt(std::hypot(y[0], y[1] + mu / 4) + std::hypot(y[0], y[1] - mu / 4) + mu / 2);
    }
};

inline std::array<double, 4> flatPosition(const gr::State& y) {
    const double d = std::hypot(y[0], y[1]);
    const double u = std::sqrt(d - y[1]);
    const double v = std::sqrt(d + y[1]);
    return {u * std::cos(y[5]), u * std::sin(y[5]), v * std::cos(y[6]), v * std::sin(y[6])};
}

inline std::array<double, 4> flatVelocity(const gr::State& y, const gr::State& dy) {
    const double d = std::hypot(y[0], y[1]);
    const double u = std::sqrt(d - y[1]);
    const double v = std::sqrt(d + y[1]);
    const double du = (y[0] * dy[0] / d + (y[1] / d - 1) * dy[1]) / (2 * u);
    const double dv = (y[0] * dy[0] / d + (y[1] / d + 1) * dy[1]) / (2 * v);
    return {du * std::cos(y[5]) - u * std::sin(y[5]) * dy[5], du * std::sin(y[5]) + u * std::cos(y[5]) * dy[5],
        dv * std::cos(y[6]) - v * std::sin(y[6]) * dy[6], dv * std::sin(y[6]) + v * std::cos(y[6]) * dy[6]};
}

inline int runIntegratorSelfTests() {
    int passed = 0, failed = 0;
    auto check = [&](bool ok, const char* name, double error) {
        std::cout << (ok ? "PASS " : "FAIL ") << name << " error=" << std::setprecision(12) << error << '\n';
        ok ? ++passed : ++failed;
    };
    TangherliniMetric flat;
    for (bool photon : {false, true}) {
        gr::Initial initial{"flat", 1.8, .7, {.05, .12, .3, .2}, photon, 1, .2, .4};
        auto p = gr::initialParticle(initial, flat);
        const auto q0 = flatPosition(p.y);
        gr::State dy{};
        gr::derivative(p.y, p, flat, dy);
        const auto v0 = flatVelocity(p.y, dy);
        for (int i = 0; i < 400; ++i) gr::advance(p, .025, flat);
        const auto q1 = flatPosition(p.y);
        double error = 0;
        for (std::size_t i = 0; i < 4; ++i) error = std::max(error, std::abs(q1[i] - q0[i] - v0[i] * p.affine));
        check(p.status == gr::Status::Active && error < 1e-7, photon ? "Minkowski null Cartesian line" : "Minkowski timelike Cartesian line", error);
        const auto d = gr::diagnostics(p, flat);
        const double expectedGamma = photon ? 1 : 1 / std::sqrt(1 - (.05 * .05 + .12 * .12 + .3 * .3 + .2 * .2));
        const double timeError = std::abs(p.y[4] - expectedGamma * p.affine);
        check(timeError < 1e-9 && d.constraint < 1e-8, photon ? "Minkowski null affine time" : "Minkowski massive proper time", timeError);
    }
    TangherliniMetric schwarzschild{1};
    const double r0 = 3;
    const double rho0 = .5 * r0 * std::sqrt(r0 * r0 - 1);
    auto massive = gr::initialParticle({"radial", rho0, 0, {0, 0, 0, 0}}, schwarzschild);
    for (int i = 0; i < 120; ++i) gr::advance(massive, .025, schwarzschild);
    const double actualSquared = std::pow(schwarzschild.radius(massive.y), 2);
    const double expectedSquared = r0 * r0 - massive.affine * massive.affine / (r0 * r0);
    check(massive.status == gr::Status::Active && std::abs(actualSquared - expectedSquared) < 1e-8, "Tangherlini exact radial timelike", std::abs(actualSquared - expectedSquared));
    auto photon = gr::initialParticle({"radial photon", rho0, 0, {-1, 0, 0, 0}, true}, schwarzschild);
    const double E = photon.E;
    for (int i = 0; i < 80; ++i) gr::advance(photon, .025, schwarzschild);
    const double actualRadius = schwarzschild.radius(photon.y);
    const double expectedRadius = r0 - E * photon.affine;
    check(photon.status == gr::Status::Active && std::abs(actualRadius - expectedRadius) < 1e-8, "Tangherlini exact radial null", std::abs(actualRadius - expectedRadius));
    const auto dp = gr::diagnostics(photon, schwarzschild);
    check(std::abs(dp.localSpeed - 1) < 1e-8 && dp.localEnergy > 1, "Tangherlini null local speed and blueshift", std::abs(dp.localSpeed - 1));
    auto circular = gr::initialParticle({"photon sphere", std::sqrt(.5), 0, {0, 0, std::sqrt(.5), std::sqrt(.5)}, true}, schwarzschild);
    for (int i = 0; i < 80; ++i) gr::advance(circular, .025, schwarzschild);
    const double circularError = std::abs(schwarzschild.radius(circular.y) - std::sqrt(2.0));
    check(circular.status == gr::Status::Active && circularError < 1e-8, "Tangherlini photon sphere r=sqrt(2mu)", circularError);
    auto invalid = gr::initialParticle({"invalid", 1, 0, {1, 0, 0, 0}}, flat);
    auto invalidNull = gr::initialParticle({"invalid null", 1, 0, {0, 0, 0, 0}, true}, flat);
    check(invalid.status == gr::Status::Invalid && invalidNull.status == gr::Status::Invalid, "Reject massive speed c and zero photon direction", 0);
    auto stopped = gr::initialParticle({"on horizon cutoff", schwarzschild.floor, 0, {0, 0, 0, 0}}, schwarzschild);
    auto axis = gr::initialParticle({"on axis cutoff", schwarzschild.floor, 2, {0, 0, 0, 0}}, schwarzschild);
    check(stopped.status == gr::Status::CentralHorizon && axis.status == gr::Status::AxisLimit, "Distinguish horizon rod and coordinate axis", 0);
    std::cout << "ANALYTIC RESULT " << passed << "/" << passed + failed << " passed\n";
    return failed ? 1 : 0;
}

}

#include <iostream>
#include <iomanip>
#include <array>
#include <string>
#include <cmath>
#include <algorithm>

namespace grmetriccheck {

using Matrix=std::array<double,9>;
inline Matrix multiply(const Matrix&a,const Matrix&b){Matrix c{};for(int i=0;i<3;i++)for(int j=0;j<3;j++){long double v=0;for(int k=0;k<3;k++)v+=static_cast<long double>(a[3*i+k])*b[3*k+j];c[3*i+j]=static_cast<double>(v);}return c;}
inline Matrix scale(Matrix a,double c){for(double&v:a)v*=c;return a;}
inline Matrix add(const Matrix&a,const Matrix&b,double c=1){Matrix out=a;for(int i=0;i<9;i++)out[i]+=c*b[i];return out;}
inline double norm(const Matrix&a){double v=0;for(double x:a)v=std::max(v,std::abs(x));return v;}
inline double trace(const Matrix&a){return a[0]+a[4]+a[8];}
inline double determinant(const Matrix&a){return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);}
inline Matrix covDerivative(const gr::MetricSample&m,bool dz){return scale(multiply(multiply(m.cov,dz?m.dzInv:m.drInv),m.cov),-1);}
inline Matrix flux(const gr::SaturnMetric&m,double r,double z,bool dz){const auto s=m(r,z);return scale(multiply(s.inv,covDerivative(s,dz)),r);}
inline Matrix fluxDerivative(const gr::SaturnMetric&m,double r,double z,bool dz,double h){
 const auto a=flux(m,r+(dz?0:-2*h),z+(dz?-2*h:0),dz);
 const auto b=flux(m,r+(dz?0:-h),z+(dz?-h:0),dz);
 const auto c=flux(m,r+(dz?0:h),z+(dz?h:0),dz);
 const auto d=flux(m,r+(dz?0:2*h),z+(dz?2*h:0),dz);
 return scale(add(add(add(a,b,-8),c,8),d,-1),1/(12*h));
}

inline int runMetricSelfTests(){
 int total=0,passed=0;
 auto check=[&](bool ok,const std::string&name,double value){++total;if(ok)++passed;std::cout<<(ok?"PASS ":"FAIL ")<<"metric "<<name<<": "<<std::setprecision(12)<<value<<'\n';};
 gr::SaturnMetric metric;
 const std::array<std::array<double,2>,6> points{{{.4,.5},{1,1},{.1,-.3},{.03,.9},{.02,.4},{10,4}}};
 bool signature=true;double inverseError=0,detError=0;
 for(const auto&point:points){auto m=metric(point[0],point[1]);signature=signature&&gr::usableMetric(m);auto identity=multiply(m.inv,m.cov);identity[0]-=1;identity[4]-=1;identity[8]-=1;inverseError=std::max(inverseError,norm(identity));detError=std::max(detError,std::abs(determinant(m.cov)/(point[0]*point[0])+1));}
 check(signature,"Lorentz signature and finite exterior",signature?1:0);
 check(inverseError<1e-8,"covariant inverse identity",inverseError);
 check(detError<1e-8,"canonical determinant",detError);
 double derivativeError=0;
 for(const auto&point:std::array<std::array<double,2>,3>{{{.36,.6},{1,1},{3,-1}}}){
  const double r=point[0],z=point[1],h=1e-5;const auto m=metric(r,z),rp=metric(r+h,z),rm=metric(r-h,z),zp=metric(r,z+h),zm=metric(r,z-h);
  for(int i=0;i<9;i++){derivativeError=std::max(derivativeError,std::abs((rp.inv[i]-rm.inv[i])/(2*h)-m.drInv[i])/(1+std::abs(m.drInv[i])));derivativeError=std::max(derivativeError,std::abs((zp.inv[i]-zm.inv[i])/(2*h)-m.dzInv[i])/(1+std::abs(m.dzInv[i])));}
 }
 check(derivativeError<2e-7,"automatic derivatives vs independent differences",derivativeError);
 double pdeError=0,conformalError=0;
 for(const auto&point:std::array<std::array<double,2>,3>{{{.4,.5},{1,1},{2,2}}}){
  const double r=point[0],z=point[1];const auto m=metric(r,z);const auto dr=fluxDerivative(metric,r,z,false,.0005),dz=fluxDerivative(metric,r,z,true,.0005);
  pdeError=std::max(pdeError,norm(add(dr,dz))/(1+norm(dr)+norm(dz)));
  const auto ar=multiply(m.inv,covDerivative(m,false)),az=multiply(m.inv,covDerivative(m,true));
  const double wantedR=-1/r+r*.25*trace(add(multiply(ar,ar),multiply(az,az),-1));
  const double wantedZ=r*.5*trace(multiply(ar,az));
  conformalError=std::max(conformalError,std::abs(wantedR+m.drInvF/m.invF)/(1+std::abs(wantedR)));
  conformalError=std::max(conformalError,std::abs(wantedZ+m.dzInvF/m.invF)/(1+std::abs(wantedZ)));
 }
 check(pdeError<2e-7,"reduced vacuum matrix equations",pdeError);
 check(conformalError<1e-8,"vacuum conformal factor equations",conformalError);
 double axisError=0;
 for(double z:{-.4,.15,.65,1.3}){const double r=.0001;const auto m=metric(r,z);axisError=std::max(axisError,std::abs(std::sqrt((z>1?m.cov[4]:m.cov[8])/(r*r*m.f))-1));}
 check(axisError<1e-6,"regular axes without conical defect",axisError);
 double horizonError=0;
 for(double z:{.4,.9}){const auto m=metric(.0001,z);const double omega=z<.5?metric.omegaRing():metric.omegaCentral();horizonError=std::max(horizonError,std::abs(m.cov[0]+2*omega*m.cov[1]+omega*omega*m.cov[4]));horizonError=std::max(horizonError,std::abs(omega+m.cov[1]/m.cov[4]));}
 check(horizonError<1e-6,"null horizon generators and angular velocities",horizonError);
 const auto far=metric(8000,6000);double farError=std::max({std::abs(far.cov[0]+1),std::abs(far.cov[1]),std::abs(far.f*20000-1),std::abs(far.cov[4]/4000-1),std::abs(far.cov[8]/16000-1)});
 check(farError<.0003,"asymptotically flat normalization",farError);
 gr::SaturnParameters reverse;reverse.rotationSign=-1;gr::SaturnMetric reversed(reverse);const auto original=metric(.36,.6),reflected=reversed(.36,.6);double mirrorError=0;
 for(int i=0;i<9;i++)mirrorError=std::max(mirrorError,std::abs(original.cov[i]-(i==1||i==3?-reflected.cov[i]:reflected.cov[i])));
 check(mirrorError<1e-12,"source rotation reflection",mirrorError);
 double lo=.4,hi=2;for(int i=0;i<70;i++){double mid=(lo+hi)/2;if(metric(mid,.5).cov[0]>0)lo=mid;else hi=mid;}const auto ergo=metric((lo+hi)/2,.5);
 check(gr::usableMetric(ergo)&&std::abs(ergo.cov[0])<1e-10,"finite metric across ergosurface",std::abs(ergo.cov[0]));
 const double floor=metric.params.rhoFloor*.5;
 bool rods=metric.classify(floor,.4).status==gr::Status::RingHorizon&&metric.classify(floor,.9).status==gr::Status::CentralHorizon&&metric.classify(floor,.65).status==gr::Status::AxisLimit&&metric.classify(floor,1.3).status==gr::Status::AxisLimit;
 check(rods,"axis limits distinguished from horizons",rods?1:0);
 std::cout<<"METRIC RESULT "<<passed<<"/"<<total<<" passed\n";
 return passed==total?0:1;
}

}

#include <iostream>
#include <iomanip>

namespace grcheck {

inline int runScenarioSelfTests() {
    int passed = 0, failed = 0;
    auto check = [&](bool ok, const char* name) {
        std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
        if (ok) ++passed; else ++failed;
    };
    bool finiteAll = true, outcomes = true, timelikeCausal = true, nullCausal = true;
    double worstConstraint = 0;
    std::size_t count = 0;
    for (const auto& scene : gr::scenarios()) {
        const gr::SaturnMetric metric(scene.params);
        for (std::size_t i = 0; i < scene.objects.size(); ++i) {
            auto p = gr::initialParticle(scene.objects[i], metric);
            const auto initial = p;
            while (p.status == gr::Status::Active && p.affine < scene.duration)
                gr::advance(p, std::min(.05, scene.duration - p.affine), metric);
            const auto d = gr::diagnostics(p, metric);
            finiteAll = finiteAll && d.finite && gr::finiteState(p.y) && p.status != gr::Status::Invalid && p.status != gr::Status::StepLimit;
            worstConstraint = std::max(worstConstraint, p.maxNormalizedConstraint);
            if (p.kappa > 0) timelikeCausal = timelikeCausal && d.localSpeed < 1.000001 && d.dtDlambda > 0;
            else nullCausal = nullCausal && std::abs(d.localSpeed - 1) < 1e-6 && d.dtDlambda > 0;
            if (scene.id == "stable-torus") outcomes = outcomes && p.status == gr::Status::Active && std::hypot(p.y[0] - initial.y[0], p.y[1] - initial.y[1]) < 1e-8;
            if (scene.id == "stable-perturbed") outcomes = outcomes && p.status == gr::Status::Active;
            if (scene.id == "frame-dragging") outcomes = outcomes && std::abs(p.Lpsi) < 1e-14 && p.y[5] > .1;
            if (scene.id == "reversed-spin") outcomes = outcomes && std::abs(p.Lpsi) < 1e-14 && p.y[5] < -.1;
            if (scene.id == "two-horizons") outcomes = outcomes && p.status == (i == 0 ? gr::Status::CentralHorizon : gr::Status::RingHorizon);
            if (scene.id == "axis-chart-limit") outcomes = outcomes && p.status == gr::Status::AxisLimit;
            if (scene.id == "negative-energy") outcomes = outcomes && p.E < 0 && d.localEnergy > 0 && p.status == gr::Status::RingHorizon;
            if (scene.id == "null-critical") outcomes = outcomes && p.status == (i == 0 ? gr::Status::RingHorizon : gr::Status::Outside);
            ++count;
        }
    }
    check(finiteAll, "all GR scenarios: finite normalized trajectories and clean terminal states");
    check(outcomes, "stable orbit, frame dragging, both horizons, axis and photon threshold outcomes");
    check(worstConstraint < 1e-6, "all GR trajectories: normalized mass-shell residual < 1e-6");
    check(timelikeCausal && nullCausal, "future timelike and null local velocities");
    const auto scene = gr::scenarios()[1];
    const gr::SaturnMetric metric(scene.params);
    auto a = gr::initialParticle(scene.objects[1], metric), b = a;
    gr::Options standard, refined;
    standard.rtol = 2e-10;
    standard.atol = 2e-12;
    standard.maxStep = .05;
    refined.rtol = 2e-12;
    refined.atol = 2e-14;
    refined.maxStep = .01;
    for (int i = 0; i < 400; ++i) { gr::advance(a, .05, metric, standard); gr::advance(b, .05, metric, refined); }
    double separation = 0;
    for (std::size_t i = 0; i < 7; ++i) separation = std::max(separation, std::abs(a.y[i] - b.y[i]));
    check(a.status == gr::Status::Active && b.status == gr::Status::Active && separation < 1e-6, "independent timestep and tolerance refinement");
    std::cout << "SCENARIO RESULT " << passed << '/' << passed + failed << " passed; particles=" << count
              << " worst_normalized_constraint=" << std::setprecision(12) << worstConstraint << " refinement_difference=" << separation << '\n';
    return failed ? 1 : 0;
}

inline int runAllSelfTests() {
    const int analytic = runIntegratorSelfTests();
    const int geometry = grmetriccheck::runMetricSelfTests();
    const int scenarios = runScenarioSelfTests();
    std::cout << "GR OVERALL " << (analytic || geometry || scenarios ? "FAIL" : "PASS") << '\n';
    return analytic || geometry || scenarios ? 1 : 0;
}

}

constexpr int FontWidth = 512;
constexpr int FontHeight = 256;
constexpr const char FontRLE[] =
"/wD/AP8A/wD/AP8A/wD/ACsAAfwB/xwAARQB/wGUAQABZAH/AUgeAAEDAfABogIAAYIB/QERFwABOAHEGwABVgHZAfkB1AFMBQAB"
"FgHvAYkVAAFOAcUB8AHnAbYBSgEBFgABFAH/AZQgAAGkAegBChoAAScB/AFyIAACkJ4AARcB/QGSPAAB/AH/HAABFAH/AZQBAAFk"
"Af8BSB4AATMB/wFhAgABxAHNGAABOAHEGgABNAH+AXcBEQGJAfwBKQQAAaIB4gELFAABbAb/ASQWAAEUAf8BlB8AATMB/gFxHAAB"
"owHuAREfAAKQngABZgH/AUE8AAH8Af8cAAEUAf8BlAEAAWQB/wFIHgABcgH/ASABAAELAfoBjBUAAQEBXQHAAfAB/wHkAa0BSAEB"
"FgABqAHgAQEBAAEGAe0BmwMAAT4B/wFSFAABAQHpAf8BhQEVAQsBSAG2ASIWAAEUAf8BlB8AAbcB7wEJHAABLAH/AYMbAAEkAcAB"
"KwEAApABAAErAcABJJoAAbcB7AEDPAAB/AH/HAABFAH/AZQBAAFkAf8BSB4AAbEB4AIAAUcB/wFMFQABoQf/ASwWAAHSAbQDAAHF"
"AcYCAAEEAdQBthUAAQsB/wHaHAABFAH/AZQeAAEjAf4Bmh4AAc8B5gEEGgABDQGHAfIBgwKXAYMB8gGIAQ0dAAFwAf8BNHkAAQ8B"
"+QGfPQAB/AH/HAABFAH/AZQBAAFkAf8BSBoAAVgM/wE4EQABKQH/AfMBWwFFAcUBIQFUAbgBKhYAAdMBswMAAsUCAAF1AfcBIxYA"
"AeMB7gENGwABFAH/AZQeAAGFAf8BQx4AAXcB/wFNHAABHwGoAf0B/gGqASAfAAFwAf8BNHkAAVoB/wFNPQAB/AH/PQABWAz/ATgR"
"AAFQAf8BigEAATgBxBoAAakB3gIAAQUB7AGcAQABHAHzAX8XAAFuAf8BtQEGOwABywH9AQweAAE8Af8BkxwAAR4BpwH9Af4BqAEe"
"HwABcAH/ATR5AAGrAfQBCD0AAfwB/0AAAVcB/wFAAQABAQHpAakVAAEvAf8BoQEAATgBxBoAATcB/gFzARABhAH8ASsBAAGtAdsB"
"BxYAAQcBpQL/AbYBCTkAAQsB+wHUHwABCQH8AdEaAAELAYMB8QGEAZcBmAGEAfEBhAELHQABcAH/ATR4AAEIAfMBqz4AAfcB+0AA"
"AZwB8wEGAQABLwH/AWUVAAEBAbUB/wGoAYIBygEEGgABWAHaAfoB1QFPAQABSAH/AUcBAAFOAdQB+QHZAVgRAAGlAf0BVwGWAf8B"
"wwEPAwABlQH/ATMyAAEpAf8BuiAAAesB8xoAASUBwQEsAQACkAEAASwBwQElHQABcAH/ATR4AAFOAf8BWj4AAeoB7kAAAeEBswIA"
"AXIB/wEhFgABCgGEAeYC/wH2AbUBQx0AAQcB2wGsAQABLAH8AYUBEQF2Af4BOA8AAUgB/wGNAgABhwH/Ac8BFgIAAckB7gEGMgAB"
"PgH/AaggAAHYAf8BCR0AApAcAAHgC/8BpDEAAQQF/wE8OwABnwH5AQ8+AAHcAeI8AAF0DP8BHBUAAQEBUAHcAYwB5wH/AWccAAGA"
"AfMBHAEAAZ0B7AEFAQABAQHgAawPAAGeAf8BNAMAAXcB/wHaAR8BKAH+AZAzAAE+Af8BqSAAAdoB/wEIHQACkBwAAeAL/wGkMQAB"
"BAX/ATw6AAEDAewBtz8AAc8B1jwAAXQM/wEcFgABOAHEAQABEgHqAesbAAEjAfcBdAIAAcYBxAMAAbQB1g8AAbUB/wE3BAABaQH+"
"AeMBwwHvARczAAEpAf8BuyAAAewB80EAAXAB/wE0dwABQQH/AWaAAAGBAf0BEQEAARUB/gF6GgABOAHEAgAB0gH/AQkaAAG3AdQB"
"BAIAAccBwwMAAbUB1Q8AAZIB/wGhBQABXQL/AXI0AAELAfwB1x8AAQoB/QHRQQABcAH/ATR3AAGTAf0BF4AAAcIBzQIAAVYB/wE5"
"FgABUQGqAUcBDAE4AcUBJgGTAf8B4BoAAVMB/wE+AwABnQHsAQUBAAEBAeABqw8AATAB/QH/Aa8BNgELARABTAHFAf8B/AHeARM0"
"AAHLAf4BDh4AAT0B/wGTQQABcAH/ATR3AAHjAcNAAAH8Af8+AAEJAfkBjAIAAZcB9AEFFgABWAP/AfgD/wH9AVUZAAELAeIBoQQA"
"ASwB/QGFARABdgH+ATcQAAFqAfwF/wH8AXABeAH/Ab4BBDMAAYYB/wFIHgABeAH/AU5BAAFwAf8BNBgAAagB/wFoPQAB3AH/ATQb"
"AAE1Af8BckAAAfwB/z4AAUQB/wFMAgAB2AG4FwABBQFNAaYB1gH2Af0B2gGjAS0aAAGKAe8BFgUAAVAB1QH6AdoBWBIAATYBqAHm"
"AfoB5wGnATABAAEDAcwB/wGTMwABJAH+AZ8eAAHQAecBBEEAAXAB/wE0GAABqgH/AWQ9AAHcAf8BNBsAAYYB/wEhogABPAHEfAAB"
"uQHyAQocAAEsAf8BhF0AAdcB9AEUWwAB1wHQowABOgHEfAABNAH+AXMcAAGkAe4BElwAARYB/wGJ/wACAAE5AcR9AAGkAegBChoA"
"ASYB/AFyXQABVQH1ARX/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AJsAARsB"
"ngHnAfgB2AF7AQUYAAEXAV8BqAHuAf8BqBkAAQgBUAGmAdcB9gHwAcIBXgEBGAABMAGMAc4B8QH2AdQBhAEPHAABRQL/AYQYAAHY"
"Bv8B6BoAATcBqgHnAfYB0gF7AQ8WAAFcCf8BAxcAAUgBugHjAfYB2QGgASYZAAFgAccB8wH1Ac0BZgEBtwABEAFtAcMB5wH5AdQB"
"ZxoAAR4B5wX/AbYBAxcAAcwE/wGoGQABcAf/AaMXAAEIB/8B2wEUGgABBwHaAf0B/wGEGAAB2Ab/AegZAAFtAf0F/wGEFgABXAj/"
"AcYXAAGGBv8B+AFBFwABnwb/AZu3AAGQBv8BgBkAAbMB/wHDASoBCAFIAekB/wFmFwABtAGhAVgBXgH/AagZAAFnAa4BWAEoAQoB"
"HgGFAv8BTBYAAQcBxwFoAS4BCwEUAVEB4wH/AYwaAAF9AfoBmgH/AYQYAAHYAfgeAAFEAv8BmAEnAQYBIgGBAXMdAAGOAf8BZhYA"
"ARoB/QH/AYMBGwEIAS4BtwH/Ac4WAAFMAf8B9wFoARcBDgFKAeAB/wFLtgABfwGSATYBCQEXAY4B/wH4AQwXAAEfAf8B8wETAwAB"
"TwH/AdEaAAFMAf8BqCAAAZ0B/wGTHQABUQH/Ab8ZAAEhAfYBiAFwAf8BhBgAAdgB+B4AAdIB/wGXIgABBQHqAfcBDxYAAUQB/wHE"
"BAABEAH9AfsWAAGeAf8BfgQAAT8B/wG5YQABMwGSAZAzAAG7AXwBHiIAAdwB/wEwFwABZQH/AaMEAAEBAesB/wEYGQABTAH/Aagg"
"AAFjAf8BmR0AAUwB/wGoGQABtAHiAQsBcAH/AYQYAAHYAfgdAAEzAf8B+QETIgABUgH/AaYXAAEqAf8BxAQAARAB/QHhFgABtgH/"
"AUsEAAEMAf8B+gEHXQABGAF0AdMC/wGZMwAB1QH/Af4BvQFdAQseAAECAekB/gEZFwABjwH/AW8FAAG4Af8BQhkAAUwB/wGoIAAB"
"kQH/AWEbAAEQAUgB3AH8ATwYAAFQAf8BUQEAAXAB/wGEGAAB2AH9Ac0B+AHvAb8BWhgAAW0B/wG5IwABtAH/AUYYAAG5Af8BgwEb"
"AQcBLQG3Af8BcRYAAaIB/wF+BAABPwL/AS0WAAGoAf8BaB0AAagB/wFoIQABBwFVAbQB/AH/AfEBnQE/AQEzAAEHAVYBtAH7Af8B"
"8wGeAT8BARsAAYAB/wGvGAABpQH/AVUFAAGeAf8BVxkAAUwB/wGoHwABKgH3Ad0BBxkAAfQD/wHJAUQYAAEKAeABtQIAAXAB/wGE"
"GAAB2Ab/AaEBARYAAYwB/wGGATYBvwH1Ae8BugFGHAABGQH8AeQBAhgAAQoBjgHyA/8B3wFmFwABVgH/AfcBaAEWAQ0BSgHfAf4B"
"/wFCFgABqAH/AWgdAAGoAf8BaB8AATYBlgHuAf8B+wG2AVgBCRYAAeAL/wGkFgABFgFwAc4C/wHdAX8BIRgAAWkB/wHdARUYAAGt"
"Af8BTgUAAZcB/wFgGQABTAH/AageAAEXAd0B+AE3GgAB9AP/AeoBegEBFwABhwH3ASICAAFwAf8BhBgAAaUBWgEiAQkBKQGLAfsB"
"/wFjFgABmAH/AZ4B9wX/AWobAAF4Af8BhxkAASMBugH+A/8B9QGXAQkWAAECAbIF/wHZAb8B/wFMVgABbQHWAv8BzwFxARcZAAHg"
"C/8BpBkAASsBiQHkAf8B/gHAAUkVAAFDAfwB6wElGQABpQH/AVUFAAGeAf8BVxkAAUwB/wGoHQABFQHTAfoBThwAAQEBFgFRAdkB"
"/wGAFgABKAH5AX0DAAFwAf8BhB4AAXcB/wHHFgABkAH/Af4BuAEwAQkBIgGXAf8B9wEXGgAB2QH/AScYAAEQAegB/gF9AR4BCQEu"
"Aa4B/wGxFwABBAFxAc8B9wHvAaQBFgHPAf8BP1YAAeAB/wHuAVFEAAEDAYEB/QH/AaQVAAHUAf8BQBoAAY8B/wFvBQABuAH/AUIZ"
"AAFMAf8BqBwAARcB1AH7AVQgAAEfAf4B8gEBFQABvQHaAQcDAAFwAf8BhB4AARkB/wHxFgABegH/AesBCgQAAcMB/wFcGQABPQH/"
"AccZAAF0Af8BmAQAAQQB2AH/ASscAAEIAfkB/wEgVgABbgHXAv8BxwFqARM/AAEmAYIB3gH/Af4BwQFJFAABEAH/AdMbAAFlAf8B"
"owQAAQEB6gH/ARgZAAFMAf8BqBsAARsB2AH8AVYiAAHmAf8BFxQAAQQK/wGcHAABGQH/AfAWAAFPAf8BwwUAAZAB/wFyGQABnwH/"
"AWcZAAGbAf8BZAUAAagB/wFTHAABVAH/AeZZAAE3AZcB7gH/AfoBsAFUAQcWAAHgC/8BpBYAARQBawHIAv8B3gGAASIWAAEfAf8B"
"wRsAAR8B/wHyARMDAAFPAf8B0RoAAUwB/wGoGgABIAHdAfwBWCIAASYB/wH6AQcUAAEECv8BnBwAAXUB/wHIFgABDgH5AesBCgQA"
"AcMB/wFZGAABDAH0AfcBEBkAAY0B/wGXBAABBAHZAf8BRBsAAQkB0wH/AYdbAAEHAVYBtQH8Af8B7wGaAT0BARMAAeAL/wGkEwAB"
"BwFTAbAB+gH/AfMBnwFAAQEYAAEgAf8BwBwAAbMB/wHCASkBBwFHAekB/wFmGgABTAH/AagZAAEjAeEB/AFaHAABawGXAT0BGgEH"
"AR0BXwHgAf8BrRwAAXAB/wGEFwABaAGaAUABGwEJAScBhwH7Af8BZxcAAZgB/wG3AS8BCQEiAZcB/wHzARQYAAFjAf8BpxoAAUYB"
"/wH9AXoBHAEIAS0BrgH/AfEBDBYAAaIBXQEdAQgBOwHFAf8B5wERXgABGAF1AdQC/wGZMwAB1QH/Af4BvgFeAQs6AAEfAegF/wG3"
"AQMXAAGEB/8B4BYAAYgI/wG4FgABeAf/AdkBGhwAAXAB/wGEFwABdAf/AaUBAhcAAREB1gX/Af0BXhkAAcUB/wFHGwABpwb/Af4B"
"YBcAAcwF/wHuATQYAAGoAf8BaB0AAagB/wFoJwABNAGTAZAzAAG7AX0BHh4AATAB/wHMHQABGwGfAegB+QHaAXwBBhgAAYQH/wHg"
"FgABiAj/AbgWAAEKAV4BtgHhAfoB7wHGAXUBCh0AAXAB/wGEFwABCgFdAbcB4gH6AeoBuAFWGgABDwGMAd8B+gHsAbIBOxkAAScB"
"/wHlAQIbAAEBAWQBxAHxAfsB6AGvAT0YAAEmAZsB3wH4Ad0BkQEYGQABqAH/AWgdAAGqAf8BZH4AATAB/wHM/wB9AAHXAfQBFP8A"
"/QABFgH/AYn/AP4AAVUB9QEV/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wDd"
"AAF4Av8BIxgAAQgF/wH4AdoBkAEWGQABHQGKAdAB8AH3Ad8BwgF5ASEUAAEIBP8B+AHpAcgBkgE4FgABCAn/ATAVAAEICP8BWBkA"
"ARsBhgHLAe0B+QHlAc4BnwFPAQkTAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEIAf8B8B0AAQgB/wHwBQABJQHiAf8BgBQAAQgB"
"/wHwHQABCAL/AfwBGQYAAdMC/wFMEQABCAL/AdwBBAUAAewB/xcAASgBmAHbAfYB8QHPAYMBExoAAS4BigHPAe0B9wHeAbMBXgEK"
"FgAB1gL/AYEYAAEICP8B4QEVFwABYQH4B/8B4BQAAQgJ/wGyARMUAAEICf8BMBUAAQgI/wFYGAABYgH4CP8BfBMAAQgB/wHwBwAB"
"5AH/ARQTAAEIAf8B8B0AAQgB/wHwHQABCAH/AfAEAAEpAeYB/wF3FQABCAH/AfAdAAEIAf8B/gH/AXUFAAEyAf8B/gH/AUwRAAEI"
"A/8BZQUAAewB/xYAAW4B+wb/Ae0BPRcAAQ4BogH+B/8B4QFNFAABNQH/AcIB+AHfAQEXAAEIAf8B8AMAAREBSgHkAf8BghYAAVcC"
"/wGxAUQBEQEHAR8BOwGEAb0UAAEIAf8B8AIAAQMBFAE/AZIB+AH/AccBBhMAAQgB/wHwHQABCAH/AfAeAAFbAv8BtAFJARUBBQEX"
"ATABXQGvAXITAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEIAf8B8B0AAQgB/wHwAwABLgHqAf8BbxYAAQgB/wHwHQABCAH/AeEB"
"3gHTBQABkQH+AcAB/wFMEQABCAH/AfIB+QHhAQYEAAHsAf8VAAFdAv8BpAE1AQkBDgFIAcgB/wH0AScVAAEcAdYB/wHiAX0BNgEO"
"AQYBGwFOAaEB+wH+AWkTAAGUAf8BXgGwAf8BPxcAAQgB/wHwBQABYwH/AawVAAENAe4B/wGDHAABCAH/AfAGAAE0AfMB/wFqEwAB"
"CAH/AfAdAAEIAf8B8B0AAQ4B8AH/AX8cAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEIAf8B8B0AAQgB/wHwAgABMwHtAf4BZxcA"
"AQgB/wHwHQABCAH/AeABgQH/ATEDAAEEAeoBwAGgAf8BTBEAAQgB/wHgAZYB/wFsBAAB7AH/FAABDgHwAf8BgAUAAQYBugH/Ab0U"
"AAEIAcwB/wGQAQcHAAEmAdIB/gFNEQABBgHsAfgBDwFZAf8BnhcAAQgB/wHwBQABYwH/AZgVAAFpAf8B0QEBHAABCAH/AfAHAAF1"
"Af8BzhMAAQgB/wHwHQABCAH/AfAdAAFrAf8BzgEBHAABCAH/AfAHAAHkAf8BFBMAAQgB/wHwHQABCAH/AfAdAAEIAf8B8AEAATgB"
"8AH9AWAYAAEIAf8B8B0AAQgB/wHgASMB/wGPAwABTgH/AWIBoAH/AUwRAAEIAf8B4AEaAfcB5gEJAwAB7AH/FAABaQH/AdMBAgYA"
"ARwB+gH/ASkTAAF+Af8BdQoAAQ4B0gHfAQMQAAFSAf8BrwEAAQwB9gHyAQoWAAEIAf8B8AMAAQ8BRwHiAf8BQhUAAasB/wF0HQAB"
"CAH/AfAHAAEaAf8B/QENEgABCAH/AfAdAAEIAf8B8B0AAawB/wFyHQABCAH/AfAHAAHkAf8BFBMAAQgB/wHwHQABCAH/AfAdAAEI"
"Af8B8AE+AfIB+wFZGQABCAH/AfAdAAEIAf8B4AEAAcMB6QEEAgABrAH2AQ4BoAH/AUwRAAEIAf8B4AEAAY4B/wFzAwAB7AH/FAAB"
"qwH/AXYIAAG3Af8BahIAAQwB8QG1AwABWAHSAfkB2wFgATwB/wEoAQABPQH/AUcQAAGxAf8BWAIAAawB/wFcFgABCAf/AdQBVhYA"
"Ac4B/wFFHQABCAH/AfAIAAHtAf8BJhIAAQgI/wHgFgABCAf/AbgXAAHPAf8BRR0AAQgL/wEUEwABCAH/AfAdAAEIAf8B8B0AAQgB"
"/wH6AfUB+gFSGgABCAH/AfAdAAEIAf8B4AEAAWUB/wFMAQABEQH4AaYBAAGgAf8BTBEAAQgB/wHgAQABFQH0AeoBDAIAAewB/xQA"
"Ac8B/wFGCAABhwH/AY0SAAFRAf8BOgIAAV0F/wGdAf8BKAIAAekBgg8AARUB+gH1AQsCAAFVAf8BuxYAAQgH/wH1AZMBBRUAAdsB"
"/wE4HQABCAH/AfAIAAHgAf8BMxIAAQgI/wHgFgABCAf/AbgXAAHcAf8BOAQAAVAE/wHcEwABCAv/ARQTAAEIAf8B8B0AAQgB/wHw"
"HQABCAH/Av0B+QFJGgABCAH/AfAdAAEIAf8B4AEAAQ8B9wGqAQABaQH/AUcBAAGgAf8BTBEAAQgB/wHgAgABhgH/AXsCAAHsAf8U"
"AAHcAf8BOAgAAXgB/wGbEgABiwHlAwAB4AH3AV8BEQEPAVcB8QH/ASgCAAHUAZYPAAFvAf8BqgMAAQoB9AH9ARwVAAEIAf8B8AMA"
"AQsBNAG4Af8BnxUAAc4B/wFFHQABCAH/AfAIAAHuAf8BJRIAAQgB/wHwHQABCAH/AfAdAAHPAf8BRQQAAVAE/wHcEwABCAH/AfAH"
"AAHkAf8BFBMAAQgB/wHwHQABCAH/AfAdAAEIAf8B8AFfAf4B9wFDGQABCAH/AfAdAAEIAf8B4AIAAacB9wEQAcgB5gEDAQABoAH/"
"AUwRAAEIAf8B4AIAAREB8AHuAQ8BAAHsAf8UAAHPAf8BRggAAYcB/wGNEgABpAHDAgABFgH/AY0EAAF9Af8BKAEAAQIB9AGEDwAB"
"zgH/AVMEAAGnAf8BeRUAAQgB/wHwBQABCwHzAf0BGxQAAasB/wF0HQABCAH/AfAHAAEaAf8B/AEMEgABCAH/AfAdAAEIAf8B8B0A"
"Aa0B/wFyBwABGAH/AdwTAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEIAf8B8B0AAQgB/wHwAQABZgH/AfUBPRgAAQgB/wHwHQAB"
"CAH/AeACAAFJAf8BjAH/AYsCAAGgAf8BTBEAAQgB/wHgAwABfgH/AYIBAAHsAf8UAAGsAf8BdQgAAbYB/wFqEgABpQHAAgABFgH/"
"AYsEAAF9Af8BKAEAAWcB/wFIDgABLQn/AdgVAAEIAf8B8AYAAdMB/wFEFAABaQH/AdABARwAAQgB/wHwBwABdgH/AcwTAAEIAf8B"
"8B0AAQgB/wHwHQABawH/Ac0HAAEYAf8B3BMAAQgB/wHwBwAB5AH/ARQTAAEIAf8B8B0AAQgB/wHwHQABCAH/AfACAAFuAf8B8gE4"
"FwABCAH/AfAdAAEIAf8B4AIAAQMB5gH+Af8BLQIAAaAB/wFMEQABCAH/AeADAAENAewB8gETAewB/xQAAWoB/wHSAQEGAAEbAfoB"
"/wEqEgABjQHiAwAB4AH1AVsBEAEOAVIB8AH/AUIBeAH6Ac4BAg4AAYwK/wE3FAABCAH/AfAFAAELAfMB/wE9FAABDQHvAf8BfxwA"
"AQgB/wHwBgABNAHzAf8BZxMAAQgB/wHwHQABCAH/AfAdAAEPAfEB/wF8BgABGAH/AdwTAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAd"
"AAEIAf8B8B0AAQgB/wHwAwABdQH/AfABMxYAAQgB/wHwHQABCAH/AeADAAGLAf8BzwMAAaAB/wFMEQABCAH/AeAEAAF2Af8BiQHs"
"Af8UAAEPAfEB/wF8BQABBQG3Af8BvhMAAVUB/wEwAgABXgX/AZ0D/wHZAR8OAAEDAecB/wFWBgABpAH/AZYUAAEIAf8B8AMAAQsB"
"MwG3Af8B7wEJFQABWQL/Aa8BQwEQAQYBHgE6AYMBvRQAAQgB/wHwAgABAwETAT4BkQH4Af8BxAEGEwABCAH/AfAdAAEIAf8B8B4A"
"AV0C/wGxAUgBFAEEARMBMwGKAf8B2xMAAQgB/wHwBwAB5AH/ARQTAAEIAf8B8B0AAQgB/wHwHQABCAH/AfAEAAF9Af8B7QEuFQAB"
"CAH/AfAdAAEIAf8B4AkAAaAB/wFMEQABCAH/AeAEAAEKAecB9QH2Af8VAAFgAv8BoQEzAQkBDQFGAcYB/wH1ASkTAAEPAfUBrwMA"
"AVkB0wH5Ad0BZAE7Ae8BxQFyAQsPAAFKAf8B4QEEBgABMgH/Ae4BBxMAAQgI/wH9AVsXAAFlAfkH/wHgFAABCAn/AbABEhQAAQgJ"
"/wFcFQABCAH/AfAfAAFmAfkH/wHkAUITAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEIAf8B7x0AAQgB/wHwBQABhAH/AekBKRQA"
"AQgJ/wEIFQABCAH/AeAJAAGgAf8BTBEAAQgB/wHgBQABbgP/FgABcQH8Bv8B7gFAFQABiQH/AWobAAGpAf8BdAgAAcEB/wFUEwAB"
"CAX/AfsB5QGqATkZAAEfAYwB0QHxAfgB3wHBAXkBIRQAAQgE/wH5AeoByQGSATcWAAEICf8BXBUAAQgB/wHwIAABHQGIAc0B7wH7"
"AekBuQFpAQgUAAEIAf8B8AcAAeQB/wEUEwABCAH/AfAdAAEUAf8B5R0AAQgB/wHwBgABjAH/AeYBJRMAAQgJ/wEIFQABCAH/AeAJ"
"AAGgAf8BTBEAAQgB/wHgBQABBwHiAv8XAAEqAZoB3QH3AfMB0QGEARQWAAENAdYB/QF/AQMGAAESAbMBS/8AMgABQAH/Ace/AAEj"
"Ad8B/wHbAXABLAENAQkBLQF/Ae0B9gFC/wAwAAEDAS0BzQH/AYrAAAEUAa8H/wHfATv/ADAAAQgD/wHxAR7CAAE4AZQB1QHyAfMB"
"zAF0AQ3/ADEAAQgB/wHvAbMBLv8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wDYAAEI"
"BP8B/QHqAbUBRhoAASgBmAHbAfYB8QHQAYUBFBUAAQgE/wH9Ae4BwgFlAQIXAAEBAWABwAHvAfkB3gG5AWkBFRQAARAM/wFIFAAB"
"RAH/AbgGAAEUAf8B6BMAAakB/wFmCAABtwH/AVQSAAE1Af8BxgUAAVcC/wEeBAABBwH3AfgBBw0AAWoB/wG1BgABsQH/AW0TAAG3"
"Af8BZwYAATMB/AHfAQwUAAHgCv8BlBQAAUgD/wHcGgAB1wHQHwABEAT/ARQfAAExAeoB/wHLARM2AAEICP8BaxgAAW4B+wb/Ae8B"
"QRQAAQgI/wGdFgABAQGsB/8BtBQAARAM/wFIFAABRAH/AbgGAAEUAf8B6BMAAUoB/wHEBwABGAH8Ae4BBxIAAQMB8wH6AQoEAAGV"
"Av8BXAQAAT0B/wHBDgABAQHCAf8BWwQAAV0B/wHBAQETAAEdAfIB8QEdBAABBQHQAf8BRBUAAeAK/wF7FAABSAP/AdwaAAGGAf8B"
"IR4AARAE/wEUHgABOgHwAfcBrAH/AdQBGTUAAQgB/wHwAgABBQErAbAB/wHzAQ4WAAFdAv8BpAE1AQkBDgFIAcgB/wH2ASwTAAEI"
"Af8B8AIAAQQBIAGLAv8BJxUAAVYB/wH6AXcBIQEHARwBQgGUAZ0aAAHgAf8BGBkAAUQB/wG4BgABFAH/AegTAAEDAecB/wEjBgAB"
"cwH/AZYUAAG5Af8BQgQAAdMBzAH0AZoEAAF7Af8Bgg8AASYB9wHrARUCAAEZAe4B9AEiFQABZwH/AbYEAAF9Af8BnB4AAUkB/QHD"
"AQUUAAFIAf8BhBwAATUB/wFyIQABuAH/ARQdAAFEAfQB5QE1AQABYgH5AdwBIDQAAQgB/wHwBAABBwHnAf8BRxUAAQ4B8AH/AYAF"
"AAEGAboB/wHDEwABCAH/AfAFAAHQAf8BVhUAAZ4B/wGAIQAB4AH/ARgZAAFEAf8BuAYAARQB/wHoFAABjAH/AYAGAAHRAf8BNxQA"
"AXsB/wGAAwABEgH+AYoBvAHYBAABuQH/AUQQAAF5Af8BpgIAAbIB/wFsFgABAQG9Af8BXwIAASoB+AHkAQ8dAAEkAe8B5AEXFQAB"
"SAH/AYQdAAHjAcMhAAG4Af8BFBwAAVAB+AHKARoDAAE7AekB5AEoMwABCAH/AfAFAAG/Af8BWxUAAWkB/wHTAQIGAAEcAfoB/wEt"
"EgABCAH/AfAFAAHQAf8BShUAAaEB/wFaIQAB4AH/ARgZAAFEAf8BuAYAARQB/wHoFAABLQH/Ad0FAAEtAf8B2BUAAT0B/wG+AwAB"
"TwH/AU0BgAH/ARYCAAEDAfIB+gELEAABBAHOAf8BSwFeAf8BvwEBFwABIQH0Ae4BGAECAccB/wFMHQABDAHUAfgBNhYAAUgB/wGE"
"HQABkwH9ARcgAAG4Af8BFBsAAVwB+wGmAQgFAAEfAdAB6gExMgABCAH/AfAEAAEHAeYB/wFHFQABqwH/AXYIAAG3Af8BbRIAAQgB"
"/wHwAgABBAEfAYsB/wHvAQ8VAAFyAf8BwAEPIAAB4AH/ARgZAAFEAf8BuAYAARQB/wHoFQABzgH/ATsEAAGMAf8BeRUAAQcB9wH2"
"AQUCAAGNAf4BEgFDAf8BVAIAATUB/wHGEgABMQH7AeQB7gH0ASEZAAFuAf8BrgFwAf8BpB0AAQEBrgH/AWEXAAFIAf8BhB0AAUEB"
"/wFmIAABuAH/ARRaAAEIAf8B8AIAAQUBKgGtAf8B9AEOFQABzwH/AUYIAAGHAf8BjhIAAQgH/wHkAUEWAAEKAdoB/wH1AbcBggFO"
"ARAcAAHgAf8BGBkAAUQB/wG4BgABFAH/AegVAAFvAf8BmQMAAQMB5gH9AR0WAAHBAf8BOgIAAcsB0wEAAQsB+wGSAgABcwH/AYgT"
"AAGIAv8BahoAAQEBwwH/AfsB6QETHQABfQH/AZMYAAFIAf8BhB0AAQMB7AG3IAABuAH/ARRaAAEICP8BaxYAAdwB/wE4CAABeAH/"
"AZsSAAEIBv8B/QFmGAABFAGRAewD/wH5AaABEhoAAeAB/wEYGQABRAH/AbgGAAEUAf8B6BUAARUB+gHvAQcCAAFIAf8BuxcAAYIB"
"/wF3AQABDAH7AZYCAAHKAc8CAAGwAf8BSRMAAWMC/wFAGwABJQH4Af8BVR0AAUwB/gHBAQQYAAFIAf8BhB4AAZ8B+QEPHwABuAH/"
"ARRaAAEIBP8B/QHrAbYBRxcAAc8B/wFGCAABhwH/AY4SAAEIAf8B8AIAAQ4BVAHtAf4BRRkAAQIBLgFfAZ0B8QH/AdMBBxkAAeAB"
"/wEYGQABQwH/AbgGAAEUAf8B5xYAAbEB/wFVAgABpgH/AVwXAAFEAf8BtQEAAUYB/wFZAgABjgH9AQ8BAQHsAfwBDhIAARsB8AH1"
"Af4B2gEIGwAB4AH/ARgcAAEmAfAB4gEWGQABSAH/AYQeAAFOAf8BWh8AAbgB/wEUWgABCAH/AfAdAAGsAf8BdQgAAbYB/wFnEgAB"
"CAH/AfAEAAFOAf8B1gECHAABFgHeAf8BXRkAAeAB/wEYGQABOwH/AcIGAAEfAf8B3hYAAVIB/wGyAQABDQH1AfMBChcAAQoB+gHw"
"AQIBhAH/ARsCAAFRAf8BSwEsAf8BzBMAAbcB/wFkAZoB/wGHGwAB4AH/ARgbAAENAdcB9wEzGgABSAH/AYQeAAEIAfMBqx8AAbgB"
"/wEUWgABCAH/AfAdAAFqAf8B0gEBBgABGwH6Af4BIBIAAQgB/wHwBQABxgH/AVIdAAGLAf8BjBkAAeAB/wEYGQABIwH/AecGAAFG"
"Af8BxRYAAQYB7QH6ARUBYQH/AZ4ZAAHIAf8BMQHCAd4DAAEVAf8BiQFqAf8BjRIAAWQB/wG5AQABDwHlAfsBMRoAAeAB/wEYGgAB"
"AQGwAf8BXRsAAUgB/wGEHwABqwH0AQgeAAG4Af8BFFoAAQgB/wHwHQABDgHxAf8BfAUAAQUBtwH/Aa0TAAEIAf8B8AUAAVUB/wHF"
"HQABtAH/AYIZAAHgAf8BGBoAAegB/wFFBQABpAH/AYsXAAGUAf8BbgG/Af8BPxkAAYoB/wF2AfgBoQQAAdgBxwGoAf8BThEAAR0C"
"8QEdAgABTwH/Ac0BBBkAAeAB/wEYGgABgAH/AY8cAAFIAf8BhB8AAVoB/wFNHgABuAH/ARRaAAEIAf8B8B4AAV8C/wGhATMBCQEN"
"AUYBxgH/Ad4BExMAAQgB/wHwBQABAwHhAf8BNxQAAY8BowFTASkBDQEMATABmwL/AT4ZAAHgAf8BGBoAAYAB/wHpAVoBEgEEASMB"
"jwH/AfoBJhcAATUB/wHdAf4B3wEBGQABTAH/AeQB/wFkBAABnAH6AekB/gESEQABuQH/AWMEAAGqAf8BdhkAAeAB/wEYGQABTwH+"
"Ab4BBBwAAUgB/wGEHwABDwH5AZ8eAAG4Af8BFFoAAQgB/wHwHwABcQH8Bv8BxAEkFAABCAH/AfAGAAF1Af8BqRQAAaAI/wGWGgAB"
"4AH/ARgaAAEHAb4G/wH9AWgZAAHWAv8BgRoAARAB/QL/AScEAAFfAv8B0REAAWcB/wG4BQABFgHtAfYBJBgAAeAB/wEYGAABDQHy"
"Cv8BzBQAAUgB/wGEIAABtwHsAQMdAAG4Af8BFFoAAQgB/wHwIAABKgGaAd0B9wL/Ad4BBBUAAQgB/wHwBgABEAH0AfwBHhMAAQ8B"
"WgGoAdUB8gH5AeQBsAFOGwAB4AH/ARgbAAEFAWsBxgHwAfoB5gGsATsaAAF3Av8BIxsAAc8B/wHpBQABIgL/AZMQAAEfAfIB8AEc"
"BgABXwH/Ab8BARcAAeAB/wEYGAABGAv/AcwUAAFIAf8BhCAAAWYB/wFBHQABuAH/ARSBAAEPAeAB/wF6/wA2AAFIAf8BhCAAARcB"
"/QGTHQABuAH/ARSCAAE7AfwB+gE0/wA1AAFIA/8B3DsAARAE/wEUgwABgAH/AdkBC/8ANAABSAP/Adw7AAEQBP8BFP8A/wA6AAE0"
"Cv8BNP8A9QABNAr/ATT/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/ACwAARMB3wHeAQ3/AP4AATAB"
"9gGcPAABMAH/AaBFAAHsAeA3AAEBAXEB1gH3Af8BbDkAATAB/wGgHQABHAH/AbAdAAEcAf8BsB0AATAB/wGgHQABHAH/AbB/AAFa"
"Af8BTjsAATAB/wGgRQAB7AHgNwABYQT/AWw5AAEwAf8BoB0AARwB/wGwHQABHAH/AbAdAAEwAf8BoB0AARwB/wGwgAABjgHpARU6"
"AAEwAf8BoEUAAewB4DcAAbMB/wFNAQU7AAEwAf8BoF0AATAB/wGgHQABHAH/AbC9AAEwAf8BoEUAAewB4DcAAdAB/D0AATAB/wGg"
"XQABMAH/AaAdAAEcAf8BsJ4AATIBlgHUAfUB8AHBAVMYAAEwAf8BoAEiAa0B7QH1AcIBQhkAATgBqgHmAfgB2wGaASMYAAECAXAB"
"1wH4AeEBhwEHAewB4BgAATkBrQHoAfoB5QGgASIWAAGMBf8B8BsAAQMBcwHYAfgB4QGHAQcB7AHgFgABMAH/AaABGQGjAewB9wHL"
"AUoXAAEcAf8BsB0AARwB/wGwHQABMAH/AaADAAECAZIB/wGuAQgVAAEcAf8BsB0AATAB/wGgASABqwHtAfIBtAEkAQABFwGeAegB"
"9wHDATIQAAEwAf8BoAEZAaMB7AH3AcsBShkAAVgBwwHyAfcB0wF4AQc4AAf/AXIXAAEwAf8BuAHpBP8B/AFQFwABaAH9Bf8BwBgA"
"AZkF/wG0Ae0B4BcAAWUB/QX/Ae8BLBUAAYwF/wHwGwABnQX/AbQB7QHgFgABMAH/AbYB4gT/Af0BPRYAARwB/wGwHQABHAH/AbAd"
"AAEwAf8BoAIAAQgBrAH/AZQBAhYAARwB/wGwHQABMAH/AbcB5wT/AeIBHgHfBP8B7QEPDwABMAH/AbYB4gT/Af0BPRcAAYoG/wHA"
"AQU3AAHIAVoBJAEHARgBYgHyAfUBEBYAATAC/wHZAUMBDQEmAaIB/wHrAQoVAAEuAfwB/gGbAS0BCwEiAWUBnBcAAUAB/wH2AWwB"
"GAEXAWoB9QH/AeAWAAEpAfoB5wFeARkBBwEiAYsB/wHDFwAB1AH8HQABQwH/AfQBaQEYARYBZQHzAf8B4BYAATAC/wHNAT8BDAEf"
"AagB/wGwFgABHAH/AbAdAAEcAf8BsB0AATAB/wGgAQABEgHDAf4BdxgAARwB/wGwHQABMAL/AcgBOAELAS0B0AH/AegB0gFAAQwB"
"JgHDAf8BdQ8AATAC/wHNAT8BDAEfAagB/wGwFgABPQH/AfoBeAEdARIBWQHtAf8Bej0AAXcB/wFMFgABMAH/AfoBJQQAAcQB/wFX"
"FQABlwH/AZYdAAGgAf8BdAQAAW8B/wHgFgABkwH/ATwFAAG0Af8BFxYAAdQB/B0AAaEB/wFvBAABagH/AeAWAAEwAf8B7wEWAwAB"
"DAH2AecWAAEcAf8BsB0AARwB/wGwHQABMAH/AaABHwHXAfoBWxkAARwB/wGwHQABMAH/Ae4BEwMAAUkB/wH3AR4DAAEyAf8Bpg8A"
"ATAB/wHvARYDAAEMAfYB5xYAAZ8B/wGDBAABTAH/Ad43AAEjAZoB3AH3BP8BaBYAATAB/wHDBQABZwH/AYgVAAHPAf8BKh0AAdEB"
"/wEXBAABEAH/AeAWAAHMAf8C/AL9Af4D/wE2FgAB1AH8HQAB0gH/ARYEAAEPAf8B4BYAATAB/wG1BQAB1gH5FgABHAH/AbAdAAEc"
"Af8BsB0AATAB/wHHAeYB8QFDGgABHAH/AbAdAAEwAf8BtAQAASIB/wHIBAABCgH/AcIPAAEwAf8BtQUAAdYB+RYAAdEB/wEkBQAB"
"6QH/ARA1AAEqAfAH/wFwFgABMAH/AagFAAFNAf8BlxUAAd8B/wEKHQAB4AH7BgAB9QHgFgAB3wn/ATwWAAHUAfwdAAHgAfsGAAH1"
"AeAWAAEwAf8BoAUAAdAB/BYAARwB/wGwHQABHAH/AbAdAAEwAf8B7QH/Ac8BERoAARwB/wGwHQABMAH/AaAEAAEcAf8BtAQAAQQB"
"/wHIDwABMAH/AaAFAAHQAfwWAAHgAf8BCQUAAc0B/wEfNQABoAH/AaIBLwENAQIBAAFoAf8BcBYAATAB/wHDBQABZwH/AYgVAAHP"
"Af8BKh0AAdEB/wEXBAABEAH/AeAWAAHQAf8BHh4AAdQB/B0AAdIB/wEWBAABDwH/AeAWAAEwAf8BoAUAAdAB/BYAARwB/wGwHQAB"
"HAH/AbAdAAEwAf8BoAF5Af8BzgEUGQABHAH/AbAdAAEwAf8BoAQAARwB/wG0BAABBAH/AcgPAAEwAf8BoAUAAdAB/BYAAdEB/wEk"
"BQAB6QH/ARA1AAHEAf8BEgQAAbQB/wFwFgABMAH/AfoBJAQAAcIB/wFXFQABlwH/AZYdAAGgAf8BcgQAAW4B/wHgFgABmAH/AYYe"
"AAHUAfwdAAGiAf8BbgQAAWkB/wHgFgABMAH/AaAFAAHQAfwWAAEcAf8BsB0AARwB/wGwHQABMAH/AaABAAFwAf8B0wEXGAABHAH/"
"AbAdAAEwAf8BoAQAARwB/wG0BAABBAH/AcgPAAEwAf8BoAUAAdAB/BYAAaAB/wGDBAABSgH/Ad42AAGlAf8BkAEaAQgBLQGiAv8B"
"cBYAATAC/wHXAUEBDAElAZ4B/wHrAQoVAAEtAfwB/gGaAS0BCgEhAWQBnBcAAUEB/wH1AWoBFwEWAWcB9AH/AeAWAAErAfsB/gGU"
"AS4BDAETATMBewGxFwAB1AH8HQABRAH/AfMBZgEWARUBYwHyAf8B4BYAATAB/wGgBQAB0AH8FgABHAH/AbAdAAEcAf8BsB0AATAB"
"/wGgAgABaAH+AdgBGhcAARwB/wGwHQABMAH/AaAEAAEcAf8BtAQAAQQB/wHIDwABMAH/AaAFAAHQAfwWAAE+Af8B+gF4ARwBEQFX"
"AesB/wF7NgABOgH9BP8B/AGgAf8BcBYAATAB/wG5AeoE/wH8AVEXAAFpAf0F/wHAGAABmgX/AbUB7QHgFwABXwH6Bv8B1BcAAdQB"
"/B4AAaAF/wG0Ae8B2xYAATAB/wGgBQAB0AH8FgABHAH/AbAdAAEcAf8BsB0AATAB/wGgAwABYAH9AdwBHhYAARwB/wGwHQABMAH/"
"AaAEAAEcAf8BtAQAAQQB/wHIDwABMAH/AaAFAAHQAfwXAAGNBv8BwgEGNwABRQHEAfEB8AG7AT0BXAH/AXAWAAEwAf8BoAEkAbAB"
"7gH2AcMBQxkAATsBrwHqAfgB2gGYASIYAAECAXEB2QH5AeMBiwEIAewB4BgAAS8BoQHhAfkB6gHKAYEBIRcAAdQB/B4AAQMBdQHa"
"AfkB4gGIARUB/wHJFgABMAH/AaAFAAHQAfwWAAEcAf8BsB0AAR0B/wGvHQABMAH/AaAEAAFZAfsB4AEiFQABHAH/AbAdAAEwAf8B"
"oAQAARwB/wG0BAABBAH/AcgPAAEwAf8BoAUAAdAB/BgAAVsBxQHzAfgB1AF7AQj+AAFiAf8BmlYAAS4B/wGk/wCfAAF7AW8BKAEJ"
"ASABbgHxAf8BQlUAAQwBkgH/AX//AJ8AAZQG/wGgVQABXAL/AfwBKv8AnwABGAGNAdMC8wHKAWkBAlUAAVwB+wHWAVT/AP8A/wD/"
"AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AD8AAUoBwQHuAf0BOBcAAXQB/wE0HQABgAH7"
"AeYBrAEjOwABCwGSAegB5wGPAQqZAAEkAf8BqOEAARsB+QP/ATgXAAF0Af8BNB0AAYAD/wHKOwABoAHGAR8BIAHJAZqZAAEkAf8B"
"qOEAAVwB/wG5AR0BAxgAAXQB/wE0HgABBgEwAeoB/wEROQABBQH5AT0CAAE/AfcBBJgAASQB/wGo4QABcwH/AWIaAAF0Af8BNCAA"
"AasB/wEnOQABBgH6ATwCAAE9AfkBBhgAATAB/wGgASIBrQHtAfUBwgFCGAABAgFwAdcB+AHhAYcBBwHsAeAWAAEwAf8BoAEfAaYB"
"6gH+ATgZAAFJAbsB5gH2AdgBnQErFwABeAb/AVwZAAFMAf8BgAUAAfAB3BUAATkB/wGuBgAB1wH5ARIUAAEMAfoBxQMAAQkB+AH/"
"AV0DAAFqAf8BYhEAAbAB/wFtBAABgwH/AZwVAAEzAf8BsgYAAdoB9QEQFQAB5Af/AaQbAAF4Af8BWBoAAXQB/wE0IAABoAH/ASw6"
"AAGoAcQBHgEfAcYBoRkAATAB/wG4AekE/wH8AVAXAAGZBf8BtAHtAeAWAAEwAf8BuAHoA/8BOBgAAV4G/wHcFwABeAb/AVwZAAFM"
"Af8BgAUAAfAB3BYAAdgB+gETBAABNgH/AawWAAHEAfsBDQIAAUQC/wGgAwABrAH/AR8RAAESAeEB+AExAgABQwH9AdUBChYAAckB"
"/AEbBAABQQH/AZoWAAHkB/8BixsAAXgB/wFXGgABdAH/ATQgAAGfAf8BLDoAAQ4BmgHqAekBkwELGQABMAL/AdkBQwENASYBogH/"
"AesBChUAAUAB/wH2AWwBGAEXAWoB9QH/AeAWAAEwAv8B0gFBAQwaAAHFAf8BfAEbAQcBIwFfAa8YAAEkAf8BqB0AAUwB/wGABQAB"
"8AHcFgABeQH/AWwEAAGVAf8BTRYAAYIB/wFLAgABhwH8Ab4B4wIAAQIB7AHdEwABOgH7AdoBDAEWAecB9gErFwABXwH/AX4EAAGn"
"Af8BLxsAAQsByQG/AQcbAAGPAf8BShoAAXQB/wE0IAABlAH/AUImAAEMMgABMAH/AfoBJQQAAcQB/wFXFQABoAH/AXQEAAFvAf8B"
"4BYAATAB/wH2AR0cAAHFAfcBAR0AASQB/wGoHQABTAH/AYAFAAHwAdwWAAEcAf0BywMAAQYB7QHpAQQWAAE/Af8BjgIAAcoByQFr"
"Af8BJgEAATIB/wGaFAABeAH/AaUBugH/AWQYAAEIAewB4QECAgABEwH4AcMbAAEFAbcBzwEOGgABCgE9AeoB/gEeGgABdAH/ATQg"
"AAFmAf8BvAElAQQYAAEFAWwBzQH3AfABxQGEAUIBEQEIATcBmgGfMgABMAH/AcMFAAFnAf8BiBUAAdEB/wEXBAABEAH/AeAWAAEw"
"Af8Bvx0AAW8B/wGwAU0BExsAASQB/wGoHQABTAH/AYAFAAHwAdwXAAG6Af8BKgIAAVMB/wGOFwABBgH2AdEBAAEPAfwBhgEpAf8B"
"aQEAAXQB/wFYFAABAQG4Av8BphoAAYsB/wFJAgABcgH/AVgaAAEBAaMB3QEXGgABgAL/Ae0BbxsAAXQB/wE0IAABCQGjAfoC/wE4"
"FwABvwv/AYMyAAEwAf8BqAUAAU0B/wGXFQAB4AH7BgAB9QHgFgABMAH/AaIdAAEBAV4ByAH9Af8B3AGMARgYAAEkAf8BqB0AAUwB"
"/wGABQAB8AHcFwABWgH/AYkCAAGyAf8BLxgAAboB/gEWAU8B/wFDAQAB5QGsAQABtwH+ARYVAAFnAv8BNhoAASIB/gGvAgAB1wHn"
"AQUaAAGNAekBJBsAAYAC/wHsAW4bAAF0Af8BNCAAAQgBoAH6Av8BOBcAAd4BnAEwAQcBGgFSAZQB0gH1AfIBuwFMMwABMAH/AcMF"
"AAFnAf8BiBUAAdEB/wEXBAABEAH/AeAWAAEwAf8BoCAAAQ0BPQF/AfAB4AEQFwABJAH/AagdAAFJAf8BhgQAAQgB/AHcFwABCQHx"
"AeUBAwEVAfsB0BkAAXgB/wFYAZIB+AEIAQABpAHtAQcB9AHTFQABJQHzAe4B/QHSAQgaAAG3AfsBGQE+Af8BgRoAAXYB8gEyHQAB"
"DAFIAfIB/gEfGgABdAH/ATQgAAFmAf8ByQEsAQUYAAE1PgABMAH/AfoBJAQAAcIB/wFXFQABoAH/AXIEAAFuAf8B4BYAATAB/wGg"
"IwABegH/AVkXAAEgAf8Brx0AATgB/wGxBAABUwH/AdwYAAGbAf8BRwFwAf8BcRkAATUB/wGbAdQBvQIAAWEB/wFwAf8BkBQAAQcB"
"zgH+AUUBhAH/AZgaAAFNAf8BegGjAfsBGxkAAV8B+AFDIAABmAH/AUsaAAF0Af8BNCAAAZQB/wFMWQABMAL/AdcBQQEMASUBngH/"
"AesBChUAAUEB/wH1AWoBFwEWAWcB9AH/AeAWAAEwAf8BoB0AAcIBdQEwAQ4BCgE4AdIB/wFbFwABCgH+AeYBJQECGwABCgH2Af0B"
"ZwEQARYBYAHtAf8B3BgAATsB/wGlAc4B+wEWGQABAgHvAeoB/wF6AgABHgH/AekB/wFOFAABkwH/AYcBAAEDAcQB/wFWGQABAgHg"
"AeIB9wGrGQABSgH5AVYhAAF7Af8BVxoAAXQB/wE0IAABnwH/AS9ZAAEwAf8BuQHqBP8B/AFRFwABmgX/AbUB7QHgFgABMAH/AaAd"
"AAHsBv8B3AENGAABvwT/AVwaAAGKBf8BqAHwAdwZAAHbAfoB/wGyGwABsAL/ATcDAAHcAf8B/AEPEwABUAH/AcYBBAIAAR0B7QHx"
"ASIZAAF5Av8BPxgAARYB9Qf/AaQbAAF4Af8BWBoAAXQB/wE0IAABoAH/ASxZAAEwAf8BoAEkAbAB7gH2AcMBQxgAAQIBcQHZAfkB"
"4wGLAQgB7AHgFgABMAH/AaAdAAEpAYkBzgHxAfAB0wGAARMZAAEfAa4B7QH+Af8BXBoAAQMBfgHgAfoB3wF+AQQB8AHcGQABfAL/"
"AVMbAAFtAf8B8QEDAwABmQH/AckTAAEeAe4B7wEfBAABTwH/AcoBBhgAARkB/wHTGQABJAj/AaQbAAFzAf8BYhoAAXQB/wE0IAAB"
"qgH/ASdZAAEwAf8BoCUAAewB4PkAAVQB/wFqPgABXQH/AbkBHAEDGAABdAH/ATQeAAEGAS0B6AH/ARFZAAEwAf8BoCUAAewB4PcA"
"AQEBLAHiAfUBED4AARwB+gP/ATgXAAF0Af8BNB0AAYAD/wHMWgABMAH/AaAlAAHsAeD2AAFsA/8BikAAAU0BwwHwAf4BOBcAAXQB"
"/wE0HQABgAH7AegBrgElWgABMAH/AaAlAAHsAeD2AAFsAf8B7QGYAQdcAAF0Af8BNP8A/gABdAH/ATT/AP8A/wD/AP8A/wD/AP8A"
"/wD/AP8A/wD/AP8A/wD/AP8AUwABBQHUAdsBDbsAAVYB/wFsPQABVgH/AWz+AAF8AfkBMrsAARAB5wGvPQABEAHnAa/+AAEmAfgB"
"brwAAZsB4QERPQABmwHhARG+AAEHAdQB6QEcXQABpAH8AUF8AAFXAf8BiT0AAVcB/wGJPQABVwH/AYk4AAFHAcAB8wHiAYcBBF8A"
"AYsB+wE/OwABHQGKAdAB8AH3Ad8BwgF5ASEZAAFSAf8BchgAAQgJ/wEwNQABEAH/AbwhAAEZAe0BuwEDGQABAQFgAcAB7wH5Ad4B"
"uQFpARUaAAEZAe0BuwEDGAAB4Ar/AZQYAAEZAe0BuwEDNwABAwG0ATYBCgFRAfoBe14AATwB/QFvOwABYQH4B/8B4BgAARYB6wGn"
"GQABCAn/ATA1AAEQAf8BvCEAAbUB4AETGQABAQGsB/8BtBoAAbUB4AETGQAB4Ar/AXsYAAG1AeABEx8AAXAB/wE0GwAB3QGfXQAB"
"CwHcAaU7AAFXAv8BsQFEAREBBwEfATsBhAG9GAABsAHSAQoZAAEIAf8B8D0AARAB/wG8IAABZQH3ATIaAAFWAf8B+gF3ASEBBwEc"
"AUIBlAGdGQABZQH3ATIiAAFJAf0BwwEFFwABZQH3ATIgAAFwAf8BNBoAAWUB+wEzOwABAQGXAWgGAAEDAaEBX1MAAQ0B7gH/AYM8"
"AAEIAf8B8D0AARAB/wG8PQABngH/AYBEAAEkAe8B5AEXOwABcAH/ATQZAAFSAfoBYDwAAQ4B0QH/AW8EAAEEAaoB/wGmFQABWAHD"
"AfIB9wHTAXgBBxgAATIBlgHUAfUB8AHBAVMYAAFpAf8B0QEBHgABOAGqAeYB+AHbAZoBIxcAAQgB/wHwHwABOQGtAegB+gHlAaAB"
"IhcAARAB/wG8AQEcAAEwAf8BoAEZAaMB7AH3AcsBShcAAaEB/wFaHgABSQG7AeYB9gHYAZ0BKx4AAQwB1AH4ATYWAAHkB/8BpB0A"
"AXAB/wE0GAABYAH2AV4+AAETAc4B/wF2AgABBgGvAf8BpAEDFAABigb/AcABBRcAB/8BchcAAasB/wF0HgABaAH9Bf8BwBcAAQgB"
"/wHwHgABZQH9Bf8B7wEsFgABEAH/AdABuwFfGwABMAH/AbYB4gT/Af0BPRYAAXIB/wHAAQ8cAAFeBv8B3B0AAQEBrgH/AWEXAAHk"
"B/8BixgAAeAL/wGkEgABewHvAUVAAAEQAcoB/wF9AQgBtQH/AZ4BAhQAAT0B/wH6AXgBHQESAVkB7QH/AXoXAAHIAVoBJAEHARgB"
"YgHyAfUBEBYAAc4B/wFFHQABLgH8Af4BmwEtAQsBIgFlAZwXAAEICP8B4BYAASkB+gHnAV4BGQEHASIBiwH/AcMWAAEQAv8BxQEj"
"GwABMAL/Ac0BPwEMAR8BqAH/AbAWAAEKAdoB/wH1AbcBggFOARAYAAHFAf8BfAEbAQcBIwFfAa8dAAF9Af8Bkx0AAQsByQG/AQcY"
"AAHgC/8BpBEAARMF/wHEGwAB3AH/ATQgAAEPAcYB/wHeAf8BmQEBFQABnwH/AYMEAAFMAf8B3h0AAXcB/wFMFgAB2wH/ATgdAAGX"
"Af8Blh0AAQgI/wHgFgABkwH/ATwFAAG0Af8BFxQAAQ8BpQH/AcsBAxwAATAB/wHvARYDAAEMAfYB5xcAARQBkQHsA/8B+QGgARIW"
"AAHFAfcBASEAAUwB/gHBAQQcAAEFAbcBzwEOHgABcAH/ATQ4AAHcAf8BNCEAARgB9QH/AdABARYAAdEB/wEkBQAB6QH/ARAWAAEj"
"AZoB3AH3BP8BaBYAAc4B/wFFHQABzwH/ASodAAEIAf8B8B0AAcwB/wL8Av0B/gP/ATYUAAG9Ad8B/wG8HQABMAH/AbUFAAHWAfkZ"
"AAECAS4BXwGdAfEB/wHTAQcVAAFvAf8BsAFNARMeAAEmAfAB4gEWHAABAQGjAd0BFx8AAXAB/wE0WwABDAHCAf8B3gH/AZIBARUA"
"AeAB/wEJBQABzQH/AR8VAAEqAfAH/wFwFgABqwH/AXQdAAHfAf8BCh0AAQgB/wHwHQAB3wn/ATwUAAEmARoB/wG8HQABMAH/AaAF"
"AAHQAfwdAAEWAd4B/wFdFQABAQFeAcgB/QH/AdwBjAEYGgABDQHXAfcBMx0AAY0B6QEkIAABcAH/ATRaAAEPAcYB/wF+AQgBtgH/"
"AZoBARQAAdEB/wEkBQAB6QH/ARAVAAGgAf8BogEvAQ0BAgEAAWgB/wFwFgABaQH/AdABARwAAc8B/wEqHQABCAH/AfAdAAHQAf8B"
"Hh0AARAB/wG8HQABMAH/AaAFAAHQAfweAAGLAf8BjBgAAQ0BPQF/AfAB4AEQGAABAQGwAf8BXR0AAXYB8gEyIQABcAH/ATRZAAES"
"AcwB/wF3AgABBgGwAf8BoQEDEwABoAH/AYMEAAFKAf8B3hYAAcQB/wESBAABtAH/AXAWAAENAe8B/wF/HAABlwH/AZYdAAEIAf8B"
"8B0AAZgB/wGGHQABEAH/AbwdAAEwAf8BoAUAAdAB/B4AAbQB/wGCGwABegH/AVkYAAGAAf8Bjx0AAV8B+AFDfQABDgHQAf8BbwQA"
"AQQBqgH/AaUTAAE+Af8B+gF4ARwBEQFXAesB/wF7FgABpQH/AZABGgEIAS0BogL/AXAXAAFZAv8BrwFDARABBgEeAToBgwG9FAAB"
"LQH8Af4BmgEtAQoBIQFkAZwXAAEIAf8B8B0AASsB+wH+AZQBLgEMARMBMwF7AbEWAAEQAf8BvB0AATAB/wGgBQAB0AH8FgABjwGj"
"AVMBKQENAQwBMAGbAv8BPhUAAcIBdQEwAQ4BCgE4AdIB/wFbFwABTwH+Ab4BBBwAAUoB+QFWHgAB4Av/AaRTAAEBAZcBaQYAAQMB"
"ogFgFAABjQb/AcIBBhYAAToB/QT/AfwBoAH/AXAYAAFlAfkH/wHgFQABaQH9Bf8BwBcAAQgJ/wFcFgABXwH6Bv8B1BYAARAB/wG8"
"HQABMAH/AaAFAAHQAfwWAAGgCP8BlhYAAewG/wHcAQ0WAAENAfIK/wHMEwABFgH1B/8BpBgAAeAL/wGkdAABWwHFAfMB+AHUAXsB"
"CBgAAUUBxAHxAfABuwE9AVwB/wFwGQABHwGMAdEB8QH4Ad8BwQF5ASEWAAE7Aa8B6gH4AdoBmAEiFwABCAn/AVwXAAEvAaEB4QH5"
"AeoBygGBASEWAAEQAf8BvB0AATAB/wGgBQAB0AH8FgABDwFaAagB1QHyAfkB5AGwAU4XAAEpAYkBzgHxAfAB0wGAARMXAAEYC/8B"
"zBMAASQI/wGkvgABtwGGXgABkwGqHQABZwHTAQP/AH4AATgB/gEUXQABFgH+ATcdAAHnAWP/AH8AAVQB/gExXQABMAH/AVIcAAEH"
"Af0BewEE/wB+AAEKAbIB9AH1ATdbAAECAZsB8QH4AVcbAAF4AeoB+wGA/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/"
"AP8A/wD/AP8A/wD/AP8A/wD/APMAAbQB/wEYOwABwgH2AcwBR/8AvwABtAH/ARg7AAHEAv8B9gEb/wD9AAETAb8B/wF+/wD+AAE0"
"Af8B3gEB+gABwgGYAU0BCrsAAeQH/wGkFwABJAH/AbgDAAEsAegB6gEvGgABzwH/AUAbAAEDAXkB4QH6AfUBwgFBFgABBAr/ARAW"
"AAECAXEB0wELAW4B5wHxAZ0BERYAAugCAAFUAf8BeAIAAcgB/wEMdQABxAL/AfgBuAFtASK4AAHkB/8BixcAASQB/wG4AgABMgHs"
"AeYBKRoAAQEB1QH/AaEaAAEEAbUF/wH8AVAVAAEECv8BEBUAAQEBrgL/ASsB/QH/Af0B/wHSAQsVAALoAgABVAH/AXgCAAHIAf8B"
"DD0AAQUBnQF9NgABJwFyAb0B+gL/AdgBjQFCAQW5AAELAckBvwEHFwABJAH/AbgBAAE4Ae8B4QEkGwABUwL/AfUBDRkAAXIB/wHZ"
"AUMBDQEmAaIB/wHrAQoZAALsGgABVgH/AfQBTwFLAf8BlAEeAdcB/wF/FQAC6AIAAVQB/wF4AgAByAH/AQw9AAEHAaYB/wGWAQI3"
"AAEOAVQBnwHoAv8B8QGsAUe2AAEFAbcBzwEOGAABJAH/AbgBPgHzAdwBHxwAAc0B7wGQAf8BYxkAAd0B+gElBAABxAH/AVcZAALs"
"GgABrQH/AXcBAAFUAf8BeAEAAUMB/wHTFQAC6AIAAVQB/wF4AgAByAH/AQw+AAEBAYYB/wGsAQc5AAEDAWoB7QL/AaS1AAEBAaMB"
"3QEXGQABJAH/AeIB9QH/AZYcAAFJAf8BhQEjAf4BxBgAAQ4B/wHDBQABZwH/AYgZAALsGgAB2AH/AR4BAAFUAf8BeAEAAQIB+QH7"
"FQAC6AIAAVQB/wF4AgAByAH/AQw0AAHcDf8BqBIAAeAL/wGkFwABDwFUAZ8B6AL/AfIBrQFHtQABjQHpASQaAAEkAv8B0QHQAf8B"
"TBsAAcMB9wEXAQABwQH/ASYXAAEpAf8BqAUAAU0B/wGXGQAC7BoAAeQB/wEFAQABVAH/AXgCAAHiAf8BBxQAAugCAAFUAf8BeAIA"
"AcgB/wEMEwABBAj/AQgXAAHcDf8BqBIAAeAL/wGkFAABKgF0Ab8B+wL/AdkBjgFDAQW2AAF2AfIBMhsAASQB/wHaARABKQH2AesB"
"GhkAAT8B/wGXAgABYAH/AYYXAAEwAf8BwwUAAWcB/wGIGQAC7BoAAdMB/wEhAQABVAH/AXgBAAECAfQB9hUAAeMB+gEDAQABVAH/"
"AXgCAAHgAf8BBhMAAQQI/wEIIQABAQGFAf8BrQEHMgABxwL/AfgBuQFuASO5AAFfAfgBQxwAASQB/wG4AgABaAH/Ab4BAhgAAboB"
"/AEjAgABCwHzAeQBAxYAATAB/wH6ASQEAAHCAf8BVxkAAecB+BoAAaEB/wF8AQABVAH/AXgBAAFJAf8BwhUAAcYB/wFBAQABVAH/"
"AXgBAAEpAf0B6z4AAQcBpgH/AZYBAjMAAcMBmQFOAQu7AAFKAfkBVh0AASQB/wG4AwABsQH/AXoXAAE1Af8BqQQAAZ4B/wFIFgAB"
"MAL/AdcBQQEMASUBngH/AesBChkAAcoB/wFaAQYYAAE/Af8B9gJgAf8BggFZAe0B/wFfFQABdgH/AeIBUgFgAf8BggFGAdYB/wGe"
"PgABBQGeAX7zAAEWAfUH/wGkFwABJAH/AbgDAAEUAeYB+wE4FgABsAH/ATIEAAE9Af8BqRYAATAB/wG/Ae4E/wH8AVEaAAF2A/8B"
"hBgAAZIH/wGxAQEVAAEIAcIH/wHVARh2AAHgC/8BpLEAASQI/wGkFwABJAH/AbgEAAFFAf4B3wEPFAABKwH+AbsGAAHbAfgBEhUA"
"ATAB/wGgASgBsgHvAfYBwwFDGwABBAF+AdwB/AGEGQABZwHTAfoB/wH8Ad0BfQEGFwABBAFjAb0B9AH/AfYBvAFpAQV3AAHgC/8B"
"pP8AEwABMAH/AaBBAAFUAf8BeB0AAVQB/wF4/wCaAAEwAf8BoEEAAVQB/wF4HQABVAH/AXj/AJoAATAB/wGgQQABVAH/AXgdAAFU"
"Af8BeP8AmgABMAH/AaBBAAFUAf8BeB0AAVQB/wF4/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wD/AP8A/wBLAA==";
constexpr std::array<std::uint32_t,123> FontCodes = {32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,72,73,74,75,76,77,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,105,106,107,108,109,110,111,112,113,114,115,116,117,118,119,120,121,122,123,124,125,126,176,177,178,183,215,243,261,262,263,280,281,322,324,346,347,377,378,380,954,955,961,964,966,968,8211,8594,8722,8805};
constexpr std::array<float,123> FontAdvances = {6.3594f,8.0156f,9.2031f,16.7656f,12.7188f,19.0000f,15.5938f,5.5000f,7.7969f,7.7969f,10.0000f,16.7656f,6.3594f,7.2188f,6.3594f,6.7344f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,12.7188f,6.7344f,6.7344f,16.7656f,16.7656f,16.7656f,10.6094f,20.0000f,13.6875f,13.7188f,13.9688f,15.4062f,12.6406f,11.5000f,15.5000f,15.0469f,5.9062f,5.9062f,13.1094f,11.1406f,17.2500f,14.9688f,15.7500f,12.0625f,15.7500f,13.8906f,12.7031f,12.2188f,14.6406f,13.6875f,19.7812f,13.7031f,12.2188f,13.7031f,7.7969f,6.7344f,7.7969f,16.7656f,10.0000f,10.0000f,12.2500f,12.7031f,11.0000f,12.7031f,12.3125f,7.0469f,12.7031f,12.6719f,5.5625f,5.5625f,11.5781f,5.5625f,19.4844f,12.6719f,12.2344f,12.7031f,12.7031f,8.2188f,10.4219f,7.8438f,12.6719f,11.8438f,16.3594f,11.8438f,11.8438f,10.5000f,12.7188f,6.7344f,12.7188f,16.7656f,10.0000f,16.7656f,8.0156f,6.3594f,16.7656f,12.2344f,12.2500f,13.9688f,11.0000f,12.6406f,12.3125f,5.6875f,12.6719f,12.7031f,10.4219f,13.7031f,10.5000f,10.5000f,11.7812f,11.8438f,12.7031f,12.0469f,13.1875f,13.1875f,10.0000f,16.7656f,16.7656f,16.7656f};

#define SDL_MAIN_HANDLED
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace ui {

constexpr double Pi = 3.14159265358979323846;
constexpr int Width = 1360;
constexpr int Height = 880;

struct Color { Uint8 r, g, b, a = 255; };
constexpr Color Background{10, 15, 25};
constexpr Color Panel{17, 24, 37};
constexpr Color Plot{11, 18, 30};
constexpr Color Border{42, 55, 74};
constexpr Color Text{226, 233, 242};
constexpr Color Muted{146, 162, 181};
constexpr Color Amber{231, 173, 90};
constexpr Color Cyan{82, 205, 235};
constexpr Color Green{131, 224, 172};
constexpr Color Coral{248, 147, 132};
constexpr std::array<Color, 6> Series{Cyan, Green, Coral, Color{192, 162, 244}, Amber, Color{222, 222, 239}};

std::string number(double v, int digits = 3) {
    if (!std::isfinite(v)) return "n/d";
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s << std::fixed << std::setprecision(digits) << v;
    return s.str();
}

std::string scientific(double v) {
    if (!std::isfinite(v)) return "n/d";
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s << std::scientific << std::setprecision(1) << v;
    return s.str();
}

std::vector<std::uint32_t> codepoints(std::string_view text) {
    std::vector<std::uint32_t> result;
    for (std::size_t i = 0; i < text.size();) {
        const auto c = static_cast<unsigned char>(text[i++]);
        std::uint32_t point = c;
        int extra = 0;
        if ((c & 0xE0) == 0xC0) { point = c & 0x1F; extra = 1; }
        else if ((c & 0xF0) == 0xE0) { point = c & 0x0F; extra = 2; }
        else if ((c & 0xF8) == 0xF0) { point = c & 0x07; extra = 3; }
        for (int j = 0; j < extra && i < text.size(); ++j) point = (point << 6) | (static_cast<unsigned char>(text[i++]) & 0x3F);
        result.push_back(point);
    }
    return result;
}

struct Font {
    SDL_Texture* texture = nullptr;
    SDL_Renderer* renderer = nullptr;

    explicit Font(SDL_Renderer* r) : renderer(r) {
        std::vector<unsigned char> packed;
        int accumulator = 0, bits = -8;
        const std::string alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        for (const char c : std::string_view(FontRLE)) {
            const auto v = alphabet.find(c);
            if (v == std::string::npos) continue;
            accumulator = ((accumulator & 0xFFFF) << 6) | static_cast<int>(v);
            bits += 6;
            if (bits >= 0) { packed.push_back(static_cast<unsigned char>((accumulator >> bits) & 255)); bits -= 8; }
        }
        std::vector<unsigned char> rgba(static_cast<std::size_t>(FontWidth * FontHeight) * 4, 255);
        std::size_t pixel = 0;
        for (std::size_t i = 0; i + 1 < packed.size(); i += 2) {
            for (int j = 0; j < packed[i]; ++j) {
                if (pixel >= static_cast<std::size_t>(FontWidth * FontHeight)) throw std::runtime_error("Font atlas size mismatch");
                rgba[pixel++ * 4 + 3] = packed[i + 1];
            }
        }
        if (pixel != static_cast<std::size_t>(FontWidth * FontHeight)) throw std::runtime_error("Incomplete font atlas");
        texture = SDL_CreateTexture(r, SDL_PIXELFORMAT_RGBA32, SDL_TEXTUREACCESS_STATIC, FontWidth, FontHeight);
        if (!texture || !SDL_UpdateTexture(texture, nullptr, rgba.data(), FontWidth * 4)) throw std::runtime_error(SDL_GetError());
        SDL_SetTextureBlendMode(texture, SDL_BLENDMODE_BLEND);
        SDL_SetTextureScaleMode(texture, SDL_SCALEMODE_LINEAR);
    }

    ~Font() { SDL_DestroyTexture(texture); }

    std::size_t glyph(std::uint32_t c) const {
        for (std::size_t i = 0; i < FontCodes.size(); ++i) if (FontCodes[i] == c) return i;
        return static_cast<std::size_t>('?' - 32);
    }

    float width(std::string_view text, float scale = 1.0f) const {
        float w = 0;
        for (const auto c : codepoints(text)) w += FontAdvances[glyph(c)] * scale;
        return w;
    }

    void draw(float x, float y, std::string_view text, Color color = Text, float scale = 1.0f) {
        SDL_SetTextureColorMod(texture, color.r, color.g, color.b);
        SDL_SetTextureAlphaMod(texture, color.a);
        for (const auto c : codepoints(text)) {
            const auto i = glyph(c);
            const SDL_FRect source{static_cast<float>((i % 16) * 32), static_cast<float>((i / 16) * 32), 32, 32};
            const SDL_FRect destination{x, y, 32 * scale, 32 * scale};
            SDL_RenderTexture(renderer, texture, &source, &destination);
            x += FontAdvances[i] * scale;
        }
    }

    float wrap(float x, float y, float maxWidth, std::string_view text, Color color = Text, float scale = 0.8f, int maxLines = 4) {
        std::istringstream input{std::string(text)};
        std::string word, line;
        int count = 0;
        const float spacing = 26 * scale;
        while (input >> word) {
            const std::string next = line.empty() ? word : line + " " + word;
            if (!line.empty() && width(next, scale) > maxWidth) {
                draw(x, y, line, color, scale);
                y += spacing;
                if (++count >= maxLines) return y;
                line = word;
            } else line = next;
        }
        if (!line.empty()) { draw(x, y, line, color, scale); y += spacing; }
        return y;
    }
};

void setColor(SDL_Renderer* r, Color c) { SDL_SetRenderDrawColor(r, c.r, c.g, c.b, c.a); }
void fill(SDL_Renderer* r, SDL_FRect rect, Color c) { setColor(r, c); SDL_RenderFillRect(r, &rect); }
void line(SDL_Renderer* r, float x1, float y1, float x2, float y2, Color c) { setColor(r, c); SDL_RenderLine(r, x1, y1, x2, y2); }

void circle(SDL_Renderer* r, float x, float y, float radius, Color c, bool solid = false) {
    setColor(r, c);
    if (solid) {
        for (int yy = -static_cast<int>(std::ceil(radius)); yy <= static_cast<int>(std::ceil(radius)); ++yy) {
            const float dx = std::sqrt(std::max(0.0f, radius * radius - yy * yy));
            SDL_RenderLine(r, x - dx, y + yy, x + dx, y + yy);
        }
    } else {
        SDL_FPoint points[81];
        for (int i = 0; i <= 80; ++i) points[i] = {x + radius * static_cast<float>(std::cos(2 * Pi * i / 80)), y + radius * static_cast<float>(std::sin(2 * Pi * i / 80))};
        SDL_RenderLines(r, points, 81);
    }
}

bool contains(SDL_FRect r, float x, float y) { return x >= r.x && x <= r.x + r.w && y >= r.y && y <= r.y + r.h; }

struct Record {
    double t;
    std::size_t object;
    gr::State y;
    bs::Vec4 q;
    double energy, Lphi, Lpsi, drift;
    double localSpeed, kappa;
    bs::Status status;
};

struct Lab {
    std::vector<bs::Preset> scenes = bs::presets();
    bs::Preset scene;
    std::vector<bs::Particle> objects;
    std::deque<Record> records;
    std::vector<double> recordedTimes;
    std::vector<bs::Status> recordedStatuses;
    int index = 0;
    int projection = 0;
    double elapsed = 0;
    double velocityScale = 1;
    double speed = 1;
    double yaw = -0.40;
    double pitch = 0.93;
    double rotation4 = 0.60;
    double zoom = 1;
    double viewExtent = 2;
    bool paused = false;
    bool trails = true;
    bool showField = false;
    bool autoFit = true;
    bool help = false;
    bool custom = false;
    std::string notice;
    std::string outputPrefix = "black-saturn-gr";

    Lab() { select(0); }

    void captureRecord() {
        for (std::size_t i = 0; i < objects.size(); ++i) {
            const auto& o = objects[i];
            if (recordedTimes[i] == o.t && recordedStatuses[i] == o.status) continue;
            const auto d = bs::diagnostics(o, scene.params);
            records.push_back({o.t, i, o.geodesic.y, o.q, d.energy, d.Lphi, d.Lpsi, d.relativeEnergyDrift, d.speed, o.geodesic.kappa, o.status});
            recordedTimes[i] = o.t;
            recordedStatuses[i] = o.status;
        }
        while (records.size() > 25000) records.pop_front();
    }

    void reset() {
        objects = bs::initialStates(scene, velocityScale);
        records.clear();
        recordedTimes.assign(objects.size(), -1);
        recordedStatuses.assign(objects.size(), bs::Status::Invalid);
        elapsed = 0;
        paused = false;
        zoom = 1;
        viewExtent = scene.extent;
        notice.clear();
        captureRecord();
        if (std::none_of(objects.begin(), objects.end(), [](const auto& o) { return o.status == bs::Status::Active; })) paused = true;
    }

    void select(int next) {
        index = (next + static_cast<int>(scenes.size())) % static_cast<int>(scenes.size());
        scene = scenes[static_cast<std::size_t>(index)];
        custom = false;
        velocityScale = 1;
        projection = scene.view == "xy" ? 1 : scene.view == "zw" ? 2 : scene.view == "weyl" ? 4 : 0;
        rotation4 = 0.60;
        yaw = -0.40;
        pitch = 0.93;
        autoFit = true;
        reset();
    }

    void evolve(double dt) {
        if (!(dt > 0) || !std::isfinite(dt)) return;
        for (auto& o : objects) bs::step(o, dt, scene.params);
        elapsed += dt;
        captureRecord();
        if (autoFit) {
            double target = scene.extent;
            for (const auto& o : objects) {
                target = std::max(target, bs::norm(o.q) * 1.12);
                for (std::size_t i = 0; i < o.tail.size(); i += 32) target = std::max(target, bs::norm(o.tail[i]) * 1.08);
            }
            viewExtent = std::max(scene.extent, std::min(target, scene.params.outerRadius * 1.1));
        }
        if (std::none_of(objects.begin(), objects.end(), [](const auto& o) { return o.status == bs::Status::Active; })) paused = true;
    }

    bool writeCSV(const std::string& path) const {
        std::ofstream out(path);
        if (!out) return false;
        out.imbue(std::locale::classic());
        out << std::setprecision(17);
        out << "scenario,object,affine,t_coordinate,rho,z_Weyl,psi,phi,p_rho,p_z,x_aux,y_aux,z_aux,w_aux,E,Lphi,Lpsi,normalized_mass_shell_residual,local_speed,kappa,status,k1,k2,k3,L,rho_cutoff\n";
        for (const auto& r : records) {
            out << scene.id << ',' << r.object << ',' << r.t;
            out << ',' << r.y[4] << ',' << r.y[0] << ',' << r.y[1] << ',' << r.y[5] << ',' << r.y[6] << ',' << r.y[2] << ',' << r.y[3];
            for (const double x : r.q) out << ',' << x;
            out << ',' << r.energy << ',' << r.Lphi << ',' << r.Lpsi << ',' << r.drift << ',' << r.localSpeed << ',' << r.kappa << ',' << bs::statusName(r.status)
                << ',' << scene.params.k1 << ',' << scene.params.k2 << ',' << scene.params.k3 << ',' << scene.params.L << ',' << scene.params.rhoFloor << '\n';
        }
        return out.good();
    }

    std::string uniqueName(const std::string& extension) const {
        const auto stamp = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
        return outputPrefix + "-" + scene.id + "-" + std::to_string(stamp) + extension;
    }
};

struct Draw {
    SDL_Renderer* renderer;
    Font font;
    Lab& lab;
    SDL_FRect plotRect{334, 139, 770, 477};
    SDL_FRect xyRect{1123, 151, 207, 204};
    SDL_FRect zwRect{1123, 380, 207, 204};
    std::vector<std::pair<SDL_FRect, int>> buttons;
    float mouseX = -1, mouseY = -1;

    Draw(SDL_Renderer* r, Lab& l) : renderer(r), font(r), lab(l) { SDL_SetRenderDrawBlendMode(r, SDL_BLENDMODE_BLEND); }

    SDL_FPoint project(const bs::Vec4& q, SDL_FRect rect, int mode, double extent) const {
        if (mode == 4) {
            const double a = q[0] * q[0] + q[1] * q[1];
            const double b = q[2] * q[2] + q[3] * q[3];
            return projectWeyl(std::sqrt(a * b), lab.scene.params.L * lab.scene.params.L + .5 * (b - a), rect, extent);
        }
        const double scale = std::min(rect.w, rect.h) / (2 * extent);
        double x = 0, y = 0;
        if (mode == 1) { x = q[0]; y = -q[1]; }
        else if (mode == 2) { x = q[2]; y = -q[3]; }
        else if (mode == 3) { x = q[0]; y = -q[2]; }
        else {
            const double a = std::cos(lab.rotation4) * q[0] + std::sin(lab.rotation4) * q[3];
            const double depth = std::sin(lab.yaw) * a + std::cos(lab.yaw) * q[1];
            x = std::cos(lab.yaw) * a - std::sin(lab.yaw) * q[1];
            y = std::cos(lab.pitch) * depth - std::sin(lab.pitch) * q[2];
        }
        return {rect.x + rect.w * 0.5f + static_cast<float>(x * scale), rect.y + rect.h * 0.5f + static_cast<float>(y * scale)};
    }

    SDL_FPoint projectWeyl(double rho, double z, SDL_FRect rect, double extent) const {
        const double L2 = lab.scene.params.L * lab.scene.params.L;
        const double range = std::max(1.05 * L2, extent * extent * .35);
        const double scale = std::min(rect.w - 50, rect.h - 30) / (2 * range);
        return {rect.x + 25 + static_cast<float>(rho * scale), rect.y + rect.h * .5f - static_cast<float>((z - .5 * L2) * scale)};
    }

    void path(const std::vector<bs::Vec4>& points, SDL_FRect rect, int mode, double extent, Color c) {
        std::vector<SDL_FPoint> vertices;
        vertices.reserve(points.size());
        for (const auto& p : points) vertices.push_back(project(p, rect, mode, extent));
        if (vertices.size() >= 2) { setColor(renderer, c); SDL_RenderLines(renderer, vertices.data(), static_cast<int>(vertices.size())); }
    }

    void bodyGeometry(SDL_FRect rect, int mode, double extent, bool mini) {
        const auto& p = lab.scene.params;
        const double L2 = p.L * p.L;
        const std::array<std::array<double, 2>, 2> rods{{{p.k3 * L2, p.k2 * L2}, {p.k1 * L2, L2}}};
        for (std::size_t rod = 0; rod < rods.size(); ++rod) {
            const Color color = rod == 0 ? Amber : Color{168, 186, 212};
            if (mode == 4) {
                const auto a = projectWeyl(0, rods[rod][0], rect, extent), b = projectWeyl(0, rods[rod][1], rect, extent);
                fill(renderer, {a.x - 3, b.y, 6, std::max(2.0f, a.y - b.y)}, color);
                if (!mini) font.draw(a.x + 10, (a.y + b.y) * .5f - 10, rod == 0 ? "horyzont pierścienia" : "horyzont centrum", color, .65f);
            } else {
                const int tracks = mini ? 4 : 14;
                for (int j = 0; j <= tracks; ++j) {
                    const double z = rods[rod][0] + (rods[rod][1] - rods[rod][0]) * j / tracks;
                    std::vector<bs::Vec4> image;
                    for (int k = 0; k <= 160; ++k) {
                        gr::State state{p.rhoFloor, z, 0, 0, 0, 2 * Pi * k / 160, 0};
                        image.push_back(bs::coordinates(state, p));
                    }
                    path(image, rect, mode, extent, {color.r, color.g, color.b, static_cast<Uint8>(j == 0 || j == tracks ? 220 : 80)});
                }
            }
        }
    }

    void grid(SDL_FRect rect, int mode, double extent) {
        if (mode == 4) {
            const auto a = projectWeyl(0, -100, rect, extent), b = projectWeyl(0, 100, rect, extent);
            line(renderer, a.x, rect.y, b.x, rect.y + rect.h, Border);
            const auto zero = projectWeyl(0, 0, rect, extent);
            line(renderer, rect.x, zero.y, rect.x + rect.w, zero.y, Border);
            for (double z : {0.0, .5, 1.0}) {
                const auto point = projectWeyl(0, z, rect, extent);
                line(renderer, point.x - 3, point.y, point.x + 3, point.y, Muted);
                font.draw(point.x + 7, point.y - 16, number(z, 1), Muted, .55f);
            }
            return;
        }
        double tick = 1;
        if (extent > 4) tick = 2;
        if (extent > 8) tick = 5;
        if (extent < 1.1) tick = 0.25;
        if (mode != 0) {
            const double scale = std::min(rect.w, rect.h) / (2 * extent);
            for (double value = -extent; value <= extent; value += tick) {
                const float x = rect.x + rect.w * .5f + static_cast<float>(value * scale);
                const float y = rect.y + rect.h * .5f + static_cast<float>(value * scale);
                line(renderer, x, rect.y, x, rect.y + rect.h, {55, 73, 96, 65});
                line(renderer, rect.x, y, rect.x + rect.w, y, {55, 73, 96, 65});
            }
            line(renderer, rect.x + rect.w / 2, rect.y, rect.x + rect.w / 2, rect.y + rect.h, {90, 110, 140, 110});
            line(renderer, rect.x, rect.y + rect.h / 2, rect.x + rect.w, rect.y + rect.h / 2, {90, 110, 140, 110});
        } else {
            const double limit = std::min(5.0, extent * 1.25);
            for (double v = -std::floor(limit); v <= limit; v += tick) {
                for (int axis = 0; axis < 2; ++axis) {
                    bs::Vec4 start{v, -limit, 0, 0}, end{v, limit, 0, 0};
                    if (axis) { start = {-limit, v, 0, 0}; end = {limit, v, 0, 0}; }
                    const auto a = project(start, rect, mode, extent), b = project(end, rect, mode, extent);
                    line(renderer, a.x, a.y, b.x, b.y, {54, 74, 99, 100});
                }
            }
            const std::array<const char*, 4> names{"x", "y", "z", "w"};
            for (int axis = 0; axis < 4; ++axis) {
                bs::Vec4 q{};
                q[axis] = lab.scene.params.L * 1.45;
                const auto c = project({0, 0, 0, 0}, rect, mode, extent), p = project(q, rect, mode, extent);
                line(renderer, c.x, c.y, p.x, p.y, {102, 122, 150, 100});
                font.draw(p.x + 5, p.y - 12, names[axis], Muted, .65f);
            }
        }
    }

    void forceField(SDL_FRect rect, int mode, double extent) {
        if (mode != 4) return;
        const gr::SaturnMetric metric(lab.scene.params);
        const double L2 = lab.scene.params.L * lab.scene.params.L;
        for (int i = 0; i < 42; ++i) for (int j = 0; j < 56; ++j) {
            const double rho = (.5 + i) * .025 * L2;
            const double z = -.2 * L2 + (.5 + j) * .025 * L2;
            const auto m = metric(rho, z);
            if (!m.valid || m.cov[0] <= 0) continue;
            const auto a = projectWeyl(rho - .0125 * L2, z + .0125 * L2, rect, extent);
            const auto b = projectWeyl(rho + .0125 * L2, z - .0125 * L2, rect, extent);
            fill(renderer, {a.x, a.y, std::max(1.0f, b.x - a.x), std::max(1.0f, b.y - a.y)}, {Amber.r, Amber.g, Amber.b, 60});
        }
    }

    void objects(SDL_FRect rect, int mode, double extent, bool mini) {
        for (std::size_t k = 0; k < lab.objects.size(); ++k) {
            const auto& o = lab.objects[k];
            const auto c = Series[k % Series.size()];
            if (lab.trails && o.tail.size() > 1) {
                const std::size_t skip = std::max<std::size_t>(1, o.tail.size() / (mini ? 1000 : 2400));
                const auto start = project(o.tail.front(), rect, mode, extent);
                auto previous = start;
                for (std::size_t i = skip; i < o.tail.size(); i += skip) {
                    const auto point = project(o.tail[i], rect, mode, extent);
                    const Uint8 alpha = static_cast<Uint8>(50 + 185 * static_cast<double>(i) / o.tail.size());
                    line(renderer, previous.x, previous.y, point.x, point.y, {c.r, c.g, c.b, alpha});
                    previous = point;
                }
                const auto end = project(o.q, rect, mode, extent);
                line(renderer, previous.x, previous.y, end.x, end.y, c);
                circle(renderer, start.x, start.y, mini ? 2.5f : 4.0f, {c.r, c.g, c.b, 150});
            }
            const auto p = project(o.q, rect, mode, extent);
            const float radius = mini ? 3.5f : 5;
            circle(renderer, p.x, p.y, radius + 5, {c.r, c.g, c.b, 22}, true);
            if (o.status == bs::Status::Active) circle(renderer, p.x, p.y, radius, c, true);
            else {
                line(renderer, p.x - radius, p.y - radius, p.x + radius, p.y + radius, c);
                line(renderer, p.x + radius, p.y - radius, p.x - radius, p.y + radius, c);
                circle(renderer, p.x, p.y, radius + 3, c);
            }
        }
    }

    void plot(SDL_FRect rect, int mode, bool mini) {
        const SDL_Rect clip{static_cast<int>(rect.x), static_cast<int>(rect.y), static_cast<int>(rect.w), static_cast<int>(rect.h)};
        SDL_SetRenderClipRect(renderer, &clip);
        fill(renderer, rect, Plot);
        const double extent = lab.viewExtent / lab.zoom;
        grid(rect, mode, extent);
        if (lab.showField) forceField(rect, mode, extent);
        bodyGeometry(rect, mode, extent, mini);
        objects(rect, mode, extent, mini);
        SDL_SetRenderClipRect(renderer, nullptr);
        if (!mini && mode != 4) {
            const double units = extent > 8 ? 5 : extent > 4 ? 2 : 1;
            const float length = static_cast<float>(units * std::min(rect.w, rect.h) / (2 * extent));
            line(renderer, rect.x + 18, rect.y + rect.h - 26, rect.x + 18 + length, rect.y + rect.h - 26, Muted);
            line(renderer, rect.x + 18, rect.y + rect.h - 30, rect.x + 18, rect.y + rect.h - 22, Muted);
            line(renderer, rect.x + 18 + length, rect.y + rect.h - 30, rect.x + 18 + length, rect.y + rect.h - 22, Muted);
            font.draw(rect.x + 18, rect.y + rect.h - 57, number(units, 0) + " L (współrzędne)", Muted, .7f);
        }
    }

    void button(SDL_FRect rect, int action, std::string_view label, bool active = false) {
        const bool hover = contains(rect, mouseX, mouseY);
        fill(renderer, rect, active ? Color{47, 91, 107} : hover ? Color{47, 61, 80} : Color{27, 38, 54});
        font.draw(rect.x + (rect.w - font.width(label, .73f)) * .5f, rect.y + 6, label, Text, .73f);
        buttons.emplace_back(rect, action);
    }

    void render() {
        buttons.clear();
        setColor(renderer, Background);
        SDL_RenderClear(renderer);
        fill(renderer, {0, 0, Width, 76}, Panel);
        font.draw(22, 8, "BLACK SATURN GR", Text, 1.35f);
        font.draw(332, 22, "dokładna metryka · geodezyjne", Muted, .91f);
        font.draw(23, 49, "Elvang–Figueras (2007)   ·   próżniowa OTW w 5D   ·   jedna płaszczyzna wirowania źródeł", Muted, .67f);
        font.draw(1010, 16, "R_AB = 0  ·  c = 1", Cyan, .80f);
        font.draw(1010, 40, "Ruch cząstek masywnych i światła", Muted, .67f);
        fill(renderer, {14, 90, 302, 772}, Panel);
        font.draw(28, 102, "SCENARIUSZE", Muted, .73f);
        for (std::size_t i = 0; i < lab.scenes.size(); ++i) {
            const SDL_FRect rect{23, 135 + static_cast<float>(i) * 33, 284, 30};
            const bool active = !lab.custom && static_cast<int>(i) == lab.index;
            const bool hover = contains(rect, mouseX, mouseY);
            if (active || hover) fill(renderer, rect, active ? Color{35, 67, 82} : Color{31, 43, 61});
            font.draw(30, rect.y + 4, number(static_cast<double>(i + 1), 0), active ? Cyan : Muted, .65f);
            font.draw(57, rect.y + 3, lab.scenes[i].title, active ? Text : Muted, .67f);
            buttons.emplace_back(rect, 100 + static_cast<int>(i));
        }
        line(renderer, 28, 682, 301, 682, Border);
        const bool photons = !lab.scene.particles.empty() && lab.scene.particles.front().photon;
        font.draw(29, 695, photons ? "ENERGIA LOKALNA FOTONU" : "LOKALNA PRĘDKOŚĆ STARTOWA", Muted, .65f);
        font.draw(29, 723, std::string(photons ? "E0 × " : "v0 × ") + number(lab.velocityScale, 2), Text, .93f);
        button({205, 718, 43, 34}, 10, "−");
        button({255, 718, 43, 34}, 11, "+");
        const float sliderX = 29, sliderY = 768, sliderW = 268;
        fill(renderer, {sliderX, sliderY, sliderW, 5}, Border);
        fill(renderer, {sliderX, sliderY, sliderW * static_cast<float>(lab.velocityScale / 2), 5}, Cyan);
        circle(renderer, sliderX + sliderW * static_cast<float>(lab.velocityScale / 2), sliderY + 2.5f, 6, Cyan, true);
        buttons.emplace_back(SDL_FRect{sliderX, sliderY - 12, sliderW, 29}, 12);
        font.wrap(29, 793, 270, photons ? "Zmienia parametr afiniczny fotonu. Prędkość światła lokalnie wynosi c." : "Prędkość mierzona lokalnie przez ZAMO. Warunek fizyczny: v < c.", Muted, .68f, 3);
        font.draw(339, 91, lab.scene.title, Text, 1.04f);
        font.draw(339, 118, "L = 1   κ1 = " + number(lab.scene.params.k1, 2) + "   κ2 = " + number(lab.scene.params.k2, 2) + "   κ3 = " + number(lab.scene.params.k3, 2), Muted, .67f);
        plot(plotRect, lab.projection, false);
        const std::array<const char*, 5> viewNames{"Mapa współrzędnych 4D → 3D", "Pomocnicza płaszczyzna x–y", "Pomocnicza płaszczyzna z–w", "Pomocnicza płaszczyzna x–z", "Weyl: ρ ≥ 0, z · jednostki L²"};
        font.draw(plotRect.x + 18, plotRect.y + 10, viewNames[lab.projection], Text, .73f);
        if (lab.projection == 0) font.draw(plotRect.x + 18, plotRect.y + 35, "obrót x–w: " + number(lab.rotation4 * 180 / Pi, 0) + "°  [Q / E]", Muted, .63f);
        if (lab.showField && lab.projection == 4) font.draw(plotRect.x + 18, plotRect.y + 35, "Pomarańczowy obszar: ergoregion g_tt > 0", Amber, .63f);
        font.draw(1125, 120, "WEYL: ρ, z", Muted, .67f);
        plot(xyRect, 4, true);
        font.draw(1125, 350, "RZUT z–w", Muted, .67f);
        plot(zwRect, 2, true);
        font.draw(xyRect.x + xyRect.w - 18, xyRect.y + xyRect.h / 2, "ρ", Muted, .65f);
        font.draw(xyRect.x + 8, xyRect.y + 1, "z", Muted, .65f);
        font.draw(zwRect.x + zwRect.w - 18, zwRect.y + zwRect.h / 2, "z", Muted, .65f);
        font.draw(zwRect.x + zwRect.w / 2 + 5, zwRect.y + 1, "w", Muted, .65f);
        font.draw(1125, 590, "φ: druga płaszczyzna ruchu", Muted, .62f);
        font.draw(342, 618, "Mapa współrzędnych, nie izometryczny obraz przestrzeni. Pręty Weyla oznaczają horyzonty.", Muted, .66f);
        button({337, 651, 98, 36}, 1, lab.paused ? "Start [SP]" : "Pauza [SP]", !lab.paused);
        button({443, 651, 90, 36}, 2, "Reset [R]");
        button({541, 651, 115, 36}, 3, "Tempo ×" + number(lab.speed, 1));
        button({664, 651, 125, 36}, 4, "Rzut [V]");
        button({797, 651, 99, 36}, 5, "Ślady [T]", lab.trails);
        button({904, 651, 91, 36}, 6, "Ergo [G]", lab.showField);
        button({1003, 651, 112, 36}, 7, "Auto [A]", lab.autoFit);
        button({1123, 651, 96, 36}, 8, "CSV [C]");
        button({1227, 651, 103, 36}, 9, "Pomoc [H]", lab.help);
        double maxE = 0, maxL = 0;
        for (const auto& o : lab.objects) { maxE = std::max(maxE, o.maxEnergyError); maxL = std::max(maxL, o.maxAngularError); }
        font.draw(340, 701, std::string(photons ? "λ = " : "τ = ") + number(lab.elapsed, 2), Text, .80f);
        font.draw(530, 704, "res. norm.: " + scientific(maxE), maxE > 1e-5 ? Coral : Muted, .70f);
        font.draw(800, 704, "|2H + κ|: " + scientific(maxL), maxL > 1e-4 ? Coral : Muted, .70f);
        font.draw(1096, 704, "E, Lψ, Lφ: stałe ruchu", Muted, .65f);
        float rowY = 735;
        for (std::size_t i = 0; i < lab.objects.size(); ++i) {
            const auto& o = lab.objects[i];
            const auto d = bs::diagnostics(o, lab.scene.params);
            circle(renderer, 347, rowY + 12, 4, Series[i % Series.size()], true);
            font.draw(361, rowY, o.name, Text, .73f);
            font.draw(515, rowY, bs::statusLabel(o.status), o.status == bs::Status::Invalid ? Coral : Muted, .63f);
            font.draw(800, rowY, "v/c=" + number(d.speed, 3) + "   t=" + number(d.coordinateTime, 2), Muted, .65f);
            font.draw(1120, rowY, "E=" + number(d.energy, 4), Muted, .65f);
            rowY += 24;
        }
        std::string description = !lab.notice.empty() ? lab.notice : std::abs(lab.velocityScale - 1) > 1e-10 ? "Zmienione warunki startowe: wynik może różnić się od scenariusza wzorcowego." : lab.scene.description;
        for (const auto& o : lab.objects) if (o.status == bs::Status::Invalid || o.status == bs::Status::AxisLimit) { description = o.geodesic.reason; break; }
        font.wrap(340, 816, 988, description, !lab.notice.empty() ? Green : Muted, .70f, 2);
        if (lab.help) renderHelp();
    }

    void renderHelp() {
        fill(renderer, {0, 0, Width, Height}, {2, 5, 10, 218});
        fill(renderer, {230, 170, 900, 537}, Panel);
        font.draw(263, 189, "STEROWANIE I ZAKRES MODELU", Text, 1.20f);
        const std::vector<std::pair<std::string, std::string>> lines{
            {"Spacja / R / .", "pauza / reset / pojedynczy krok 0,02"},
            {"Lewo / prawo", "poprzedni / następny scenariusz"},
            {"Mysz + przeciąganie", "obrót rzutu 3D; kółko myszy: zbliżenie"},
            {"Q / E; V", "obrót w płaszczyźnie x–w; zmiana rzutu"},
            {"+ / −; [ / ]", "tempo; skala v0 lub energii fotonu"},
            {"T / G / A", "ślady / ergoregion w mapie Weyla / kadr"},
            {"C / F12", "eksport bufora CSV / zapis obrazu BMP"},
            {"H / Escape", "zamknij pomoc / zamknij program"}
        };
        float y = 238;
        for (const auto& entry : lines) {
            font.draw(264, y, entry.first, Cyan, .80f);
            font.draw(520, y, entry.second, Text, .80f);
            y += 33;
        }
        line(renderer, 265, 513, 1095, 513, Border);
        font.wrap(264, 529, 825, "Dokładna stacjonarna metryka Black Saturn Elvang–Figueras. Całkujemy geodezyjne H = −1/2 dla cząstek masywnych i H = 0 dla światła. Źródła wirują w jednej płaszczyźnie; geodezyjne mogą mieć oba momenty pędu.", Muted, .80f, 4);
        font.wrap(264, 620, 825, "Całkowanie kończy się przed horyzontem lub przy granicy mapy Weyla. Oś nie jest horyzontem. τ to czas własny cząstki, λ to parametr afiniczny fotonu. E i L są zachowane konstrukcyjnie; monitorujemy normalizację geodezyjnej.", Muted, .74f, 3);
    }
};

bool screenshot(SDL_Renderer* renderer, const std::string& path) {
    SDL_Surface* image = SDL_RenderReadPixels(renderer, nullptr);
    if (!image) return false;
    const bool ok = SDL_SaveBMP(image, path.c_str());
    SDL_DestroySurface(image);
    return ok;
}

bool parseVector(const std::string& text, bs::Vec4& q) {
    std::string changed = text;
    std::replace(changed.begin(), changed.end(), ',', ' ');
    std::istringstream s(changed);
    s.imbue(std::locale::classic());
    for (double& value : q) if (!(s >> value) || !std::isfinite(value)) return false;
    std::string extra;
    return !(s >> extra);
}

double parseNumber(const std::string& text) {
    std::size_t consumed = 0;
    const double v = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(v)) throw std::runtime_error("Expected a finite number: " + text);
    return v;
}

void printReport(const Lab& lab) {
    std::cout << "scenario=" << lab.scene.id << " animation_affine=" << lab.elapsed << '\n';
    for (std::size_t i = 0; i < lab.objects.size(); ++i) {
        const auto& o = lab.objects[i];
        const auto d = bs::diagnostics(o, lab.scene.params);
        std::cout << i << " " << o.name << " status=" << bs::statusName(o.status) << " affine=" << o.t << " t_coordinate=" << d.coordinateTime << " rho=" << d.rho << " z=" << d.z
                  << " E=" << d.energy << " Lpsi=" << d.Lpsi << " Lphi=" << d.Lphi << " local_v=" << d.speed << " max_normalized_constraint=" << o.maxEnergyError << " max_abs_constraint=" << o.maxAngularError
                  << " accepted=" << o.accepted << " rejected=" << o.rejected << '\n';
    }
}

int run(int argc, char** argv) {
    Lab lab;
    bool headless = false;
    bool qProvided = false, vProvided = false, parametersChanged = false;
    bool rhoProvided = false, zProvided = false, photonRequested = false;
    double customRho = 0, customZ = 0, photonEnergy = 1;
    bs::Vec4 customQ{}, customV{};
    std::string csv, renderPath;
    double duration = -1;
    std::optional<double> requestedVelocityScale;
    std::vector<std::pair<std::string, double>> overrides;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        auto value = [&]() -> std::string { if (++i >= argc) throw std::runtime_error("Missing value for " + argument); return argv[i]; };
        if (argument == "--self-test") return grcheck::runAllSelfTests();
        if (argument == "--list") {
            for (const auto& s : lab.scenes) std::cout << s.id << "\t" << s.title << '\n';
            return 0;
        }
        if (argument == "--help") {
            std::cout << "Black Saturn GR / SDL3\nExact Elvang-Figueras2007 singly-spinning metric\n--list\n--self-test\n--scenario ID\n--headless --duration AFFINE --csv PATH\n--render-test PATH.bmp --duration AFFINE\n--rho RHO --z Z --v v_rho,v_z,v_psi,v_phi\n--q x,y,z,w (auxiliary coordinates instead of rho,z)\n--photon --photon-energy ENERGY\n--k1 N --k2 N --k3 N --spin-sign +1|-1\n--rho-cutoff N --outer-radius N\n--initial-scale N (or --velocity-scale N)\nLocal massive speed must be <1. Photon vectors specify direction.\n";
            return 0;
        }
        if (argument == "--headless") headless = true;
        else if (argument == "--scenario") {
            const std::string id = value();
            const auto it = std::find_if(lab.scenes.begin(), lab.scenes.end(), [&](const auto& s) { return s.id == id; });
            if (it == lab.scenes.end()) throw std::runtime_error("Unknown scenario: " + id);
            lab.select(static_cast<int>(it - lab.scenes.begin()));
        } else if (argument == "--duration") {
            duration = parseNumber(value());
            if (duration < 0) throw std::runtime_error("Duration must be nonnegative");
        }
        else if (argument == "--csv") csv = value();
        else if (argument == "--render-test") renderPath = value();
        else if (argument == "--q") { qProvided = parseVector(value(), customQ); if (!qProvided) throw std::runtime_error("--q requires four finite auxiliary coordinates"); }
        else if (argument == "--v") { vProvided = parseVector(value(), customV); if (!vProvided) throw std::runtime_error("--v requires four finite velocities"); }
        else if (argument == "--rho") { customRho = parseNumber(value()); rhoProvided = true; }
        else if (argument == "--z") { customZ = parseNumber(value()); zProvided = true; }
        else if (argument == "--photon") photonRequested = true;
        else if (argument == "--photon-energy") { photonEnergy = parseNumber(value()); photonRequested = true; }
        else if (argument == "--velocity-scale" || argument == "--initial-scale") requestedVelocityScale = parseNumber(value());
        else if (argument == "--k1" || argument == "--k2" || argument == "--k3" || argument == "--rho-cutoff" || argument == "--outer-radius" || argument == "--spin-sign") overrides.emplace_back(argument, parseNumber(value()));
        else throw std::runtime_error("Unknown option: " + argument);
    }
    if (requestedVelocityScale) lab.velocityScale = *requestedVelocityScale;
    for (const auto& entry : overrides) {
        if (entry.first == "--k1") lab.scene.params.k1 = entry.second;
        if (entry.first == "--k2") lab.scene.params.k2 = entry.second;
        if (entry.first == "--k3") lab.scene.params.k3 = entry.second;
        if (entry.first == "--rho-cutoff") lab.scene.params.rhoFloor = entry.second;
        if (entry.first == "--outer-radius") lab.scene.params.outerRadius = entry.second;
        if (entry.first == "--spin-sign") {
            if (entry.second != 1 && entry.second != -1) throw std::runtime_error("--spin-sign must be +1 or -1");
            lab.scene.params.rotationSign = static_cast<int>(entry.second);
        }
        parametersChanged = true;
    }
    if (qProvided && (rhoProvided || zProvided)) throw std::runtime_error("Use either --q or --rho with --z");
    if (rhoProvided != zProvided) throw std::runtime_error("Use --rho and --z together");
    if ((qProvided || rhoProvided) != vProvided) throw std::runtime_error("Custom position and --v must be supplied together");
    if (qProvided || rhoProvided) {
        gr::Initial initial;
        initial.name = photonRequested ? "Własny foton" : "Własna cząstka";
        initial.localVelocity = customV;
        initial.photon = photonRequested;
        initial.photonEnergy = photonEnergy;
        if (qProvided) {
            const double a = customQ[0] * customQ[0] + customQ[1] * customQ[1];
            const double b = customQ[2] * customQ[2] + customQ[3] * customQ[3];
            initial.rho = std::sqrt(a * b);
            initial.z = lab.scene.params.L * lab.scene.params.L + .5 * (b - a);
            initial.psi = std::atan2(customQ[1], customQ[0]);
            initial.phi = std::atan2(customQ[3], customQ[2]);
        } else { initial.rho = customRho; initial.z = customZ; }
        lab.scene.particles = {initial};
    } else if (photonRequested) {
        for (auto& initial : lab.scene.particles) { initial.photon = true; initial.photonEnergy = photonEnergy; }
    }
    if (qProvided || rhoProvided || parametersChanged || photonRequested) {
        lab.scene.id = "custom";
        lab.scene.title = "Własne warunki początkowe";
        lab.scene.description = "Zadane współrzędne Weyla i cztery składowe lokalnej prędkości ZAMO. Warunki są normalizowane metryką.";
        lab.custom = true;
    }
    if (!bs::validParams(lab.scene.params) || lab.velocityScale < 0 || !std::isfinite(lab.velocityScale)) throw std::runtime_error("Invalid model parameters");
    if (duration < 0 && duration != -1) throw std::runtime_error("Duration must be nonnegative");
    lab.reset();
    if (headless || !renderPath.empty()) {
        const double end = duration >= 0 ? duration : 20;
        while (lab.elapsed < end) {
            const double dt = std::min(.025, end - lab.elapsed);
            lab.evolve(dt);
            if (lab.paused) break;
        }
        printReport(lab);
        if (!csv.empty() && !lab.writeCSV(csv)) throw std::runtime_error("Could not write CSV: " + csv);
        if (!renderPath.empty()) {
            SDL_SetMainReady();
            if (!SDL_Init(0)) throw std::runtime_error(SDL_GetError());
            SDL_Surface* surface = SDL_CreateSurface(Width, Height, SDL_PIXELFORMAT_RGBA32);
            if (!surface) throw std::runtime_error(SDL_GetError());
            SDL_Renderer* renderer = SDL_CreateSoftwareRenderer(surface);
            if (!renderer) throw std::runtime_error(SDL_GetError());
            {
                Draw draw(renderer, lab);
                draw.render();
                if (!screenshot(renderer, renderPath)) throw std::runtime_error(SDL_GetError());
                SDL_RenderPresent(renderer);
            }
            SDL_DestroyRenderer(renderer);
            SDL_DestroySurface(surface);
            SDL_Quit();
        }
        return std::any_of(lab.objects.begin(), lab.objects.end(), [](const auto& o) { return o.status == bs::Status::Invalid; }) ? 2 : 0;
    }
    SDL_SetMainReady();
    if (!SDL_Init(SDL_INIT_VIDEO)) throw std::runtime_error(SDL_GetError());
    SDL_Window* window = nullptr;
    SDL_Renderer* renderer = nullptr;
    if (!SDL_CreateWindowAndRenderer("Black Saturn GR - geodezyjne OTW / SDL3", Width, Height, SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY, &window, &renderer)) throw std::runtime_error(SDL_GetError());
    SDL_SetWindowMinimumSize(window, 960, 621);
    SDL_SetRenderLogicalPresentation(renderer, Width, Height, SDL_LOGICAL_PRESENTATION_LETTERBOX);
    SDL_SetRenderVSync(renderer, 1);
    {
        Draw draw(renderer, lab);
        bool running = true, dragging = false, screenshotRequested = false;
        Uint64 previous = SDL_GetTicksNS();
        auto adjustVelocity = [&](double delta) { lab.velocityScale = std::clamp(std::round((lab.velocityScale + delta) * 100) / 100, 0.0, 2.0); lab.reset(); };
        auto action = [&](int id) {
            if (id >= 100) { lab.select(id - 100); return; }
            if (id == 1) lab.paused = !lab.paused;
            if (id == 2) lab.reset();
            if (id == 3) lab.speed = lab.speed >= 12 ? .25 : lab.speed * 2;
            if (id == 4) lab.projection = (lab.projection + 1) % 5;
            if (id == 5) lab.trails = !lab.trails;
            if (id == 6) { lab.showField = !lab.showField; if (lab.showField) lab.projection = 4; }
            if (id == 7) { lab.autoFit = !lab.autoFit; if (lab.autoFit) lab.zoom = 1; }
            if (id == 8) {
                const auto path = lab.uniqueName(".csv");
                lab.notice = lab.writeCSV(path) ? "Zapisano bufor trajektorii: " + path : "Nie udało się zapisać CSV.";
            }
            if (id == 9) lab.help = !lab.help;
            if (id == 10) adjustVelocity(-.01);
            if (id == 11) adjustVelocity(.01);
        };
        while (running) {
            SDL_Event event;
            while (SDL_PollEvent(&event)) {
                SDL_ConvertEventToRenderCoordinates(renderer, &event);
                if (event.type == SDL_EVENT_QUIT) running = false;
                if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
                    const auto key = event.key.key;
                    if (key == SDLK_ESCAPE) { if (lab.help) lab.help = false; else running = false; }
                    if (key == SDLK_H) action(9);
                    if (key == SDLK_SPACE) action(1);
                    if (key == SDLK_R) action(2);
                    if (key == SDLK_LEFT) lab.select(lab.index - 1);
                    if (key == SDLK_RIGHT) lab.select(lab.index + 1);
                    if (key == SDLK_V) action(4);
                    if (key == SDLK_T) action(5);
                    if (key == SDLK_G) action(6);
                    if (key == SDLK_A) action(7);
                    if (key == SDLK_C) action(8);
                    if (key == SDLK_Q) lab.rotation4 -= .10;
                    if (key == SDLK_E) lab.rotation4 += .10;
                    if (key == SDLK_EQUALS || key == SDLK_PLUS || key == SDLK_KP_PLUS) lab.speed = std::min(24.0, lab.speed * 2);
                    if (key == SDLK_MINUS || key == SDLK_KP_MINUS) lab.speed = std::max(.0625, lab.speed * .5);
                    if (key == SDLK_LEFTBRACKET) adjustVelocity(-.01);
                    if (key == SDLK_RIGHTBRACKET) adjustVelocity(.01);
                    if (key == SDLK_PERIOD) { lab.evolve(.02); lab.paused = true; }
                    if (key == SDLK_F12) screenshotRequested = true;
                }
                if (event.type == SDL_EVENT_MOUSE_MOTION) {
                    draw.mouseX = event.motion.x;
                    draw.mouseY = event.motion.y;
                    if (dragging && !lab.help) { lab.yaw += event.motion.xrel * .008; lab.pitch = std::clamp(lab.pitch + event.motion.yrel * .008, -.3, 1.5); }
                }
                if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && event.button.button == SDL_BUTTON_LEFT) {
                    if (lab.help) { lab.help = false; continue; }
                    const float x = event.button.x, y = event.button.y;
                    bool hit = false;
                    for (const auto& b : draw.buttons) if (contains(b.first, x, y)) {
                        if (b.second == 12) { lab.velocityScale = std::round(std::clamp((x - 29) / 268.0, 0.0, 1.0) * 200) / 100; lab.reset(); }
                        else action(b.second);
                        hit = true;
                        break;
                    }
                    if (!hit && contains(draw.plotRect, x, y) && lab.projection == 0) dragging = true;
                }
                if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) dragging = false;
                if (event.type == SDL_EVENT_MOUSE_WHEEL && contains(draw.plotRect, draw.mouseX, draw.mouseY)) {
                    lab.zoom = std::clamp(lab.zoom * std::exp(event.wheel.y * .12), .2, 8.0);
                    lab.autoFit = false;
                }
            }
            const Uint64 now = SDL_GetTicksNS();
            const double wallDt = std::min(.05, static_cast<double>(now - previous) / 1e9);
            previous = now;
            if (!lab.paused && !lab.help) lab.evolve(wallDt * lab.speed);
            draw.render();
            if (screenshotRequested) {
                const auto path = lab.uniqueName(".bmp");
                lab.notice = screenshot(renderer, path) ? "Zapisano obraz: " + path : "Nie udało się zapisać obrazu.";
                screenshotRequested = false;
            }
            SDL_RenderPresent(renderer);
            SDL_Delay(8);
        }
        if (!csv.empty() && !lab.writeCSV(csv)) std::cerr << "Could not write " << csv << '\n';
    }
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}

}

int main(int argc, char** argv) {
    try { return ui::run(argc, argv); }
    catch (const std::exception& error) { std::cerr << "Black Saturn GR: " << error.what() << '\n'; SDL_Quit(); return 1; }
}
