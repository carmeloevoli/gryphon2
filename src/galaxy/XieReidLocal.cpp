#include "gryphon/galaxy/XieReidLocal.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <vector>

namespace gryphon::galaxy {
namespace {

// Wang et al. (2026), Fig. 1a and 11_OSBs_top_view.py. The release
// tabulates loci, not source weights. See data/reid2019_local.md.
enum Arm { Perseus, Local, Sagittarius, Carina, LoS };
struct Knot {
  double xx, yy, xx0, yy0, xx1, yy1;
  Arm arm;
};
constexpr Knot kTracks[] = {
#include "reid2019_local.inc"
};
static_assert(std::size(kTracks) == 515);
constexpr double kMapSunKpc = 8.12;
constexpr double kInnerKpc = 2.5;
constexpr double kOuterKpc = 3.5;

struct Segment {
  size_t end;
  double cumulativeLength;
};

// The knots have uneven spacing and repeated endpoints. Select by physical
// length, never by row number or by connecting different arms.
const std::vector<Segment>& segments() {
  static const auto result = [] {
    std::vector<Segment> list;
    double length = 0.;
    for (size_t i = 1; i < std::size(kTracks); ++i) {
      const auto& a = kTracks[i - 1];
      const auto& b = kTracks[i];
      if (a.arm != b.arm) continue;
      const double ds = std::hypot(b.xx - a.xx, b.yy - a.yy);
      if (ds == 0.) continue;
      length += ds;
      list.push_back({i, length});
    }
    return list;
  }();
  return result;
}

utils::Vector3d sampleArm(RandomNumberGenerator& rng) {
  const auto& lines = segments();
  const double s = rng() * lines.back().cumulativeLength;
  const auto it = std::lower_bound(lines.begin(), lines.end(), s,
      [](const Segment& seg, double value) { return seg.cumulativeLength < value; });
  const double start = it == lines.begin() ? 0. : std::prev(it)->cumulativeLength;
  const double t = (s - start) / (it->cumulativeLength - start);
  const auto& a = kTracks[it->end - 1];
  const auto& b = kTracks[it->end];
  // One normal variate along the line joining the two tabulated edges.
  // This is a modelling choice, not a measured SNR dispersion.
  const double u = rng.normal(0., 1.);
  const auto offset = [t, u](double x, double lo, double hi,
                             double xNext, double loNext, double hiNext) {
    return (1. - t) * (x + .5 * u * (hi - lo)) +
           t * (xNext + .5 * u * (hiNext - loNext));
  };
  return GalaxyXieReidLocal::heliocentric(
      offset(a.xx, a.xx0, a.xx1, b.xx, b.xx0, b.xx1),
      offset(a.yy, a.yy0, a.yy1, b.yy, b.yy0, b.yy1));
}
}  // namespace

GalaxyXieReidLocal::GalaxyXieReidLocal(const core::Input& input) : GalaxyXie2024(input) {
  if (input.R_sun() + kOuterKpc * cgs::kpc > input.R_g())
    throw std::invalid_argument("XieReidLocal requires the local 3.5 kpc disk inside the Galaxy");
}

utils::Vector3d GalaxyXieReidLocal::heliocentric(double xxKpc, double yyKpc) {
  // The published (X,Y)=(8.12-yy,xx) has the GC on the right. Rotate
  // both axes by pi into Gryphon, preserving the measured Sun offsets.
  return utils::Vector3d{(yyKpc - kMapSunKpc) * cgs::kpc, -xxKpc * cgs::kpc, 0.};
}

double GalaxyXieReidLocal::localWeight(double d) {
  if (d <= kInnerKpc) return 1.;
  if (d >= kOuterKpc) return 0.;
  return .5 * (1. + std::cos(M_PI * (d - kInnerKpc) / (kOuterKpc - kInnerKpc)));
}

utils::Vector3d GalaxyXieReidLocal::get_position(RandomNumberGenerator& rng) const {
  const auto base = GalaxyXie2024::get_position(rng);
  const double w = localWeight((base - m_sun).getR() / cgs::kpc);
  if (w == 0. || rng() >= w) return base;

  // Replace one selected event by one draw from W * p_arm normalized
  // over the support of W. No change to its height or total birth rate.
  for (size_t trial = 0; trial < 100000; ++trial) {
    auto offset = sampleArm(rng);
    if (rng() >= localWeight(offset.getR() / cgs::kpc)) continue;
    offset.z = base.z;
    const auto position = m_sun + offset;
    if (offset.getModule() >= cgs::pc && position.getModule() <= m_radius)
      return position;
  }
  throw std::runtime_error("XieReidLocal failed to sample a valid local position");
}
}  // namespace gryphon::galaxy
