#ifndef GRYPHON_GALAXY_XIE_REID_LOCAL_H
#define GRYPHON_GALAXY_XIE_REID_LOCAL_H

#include "gryphon/galaxy/Xie2024.h"

namespace gryphon::galaxy {

// Keep the reference birth rate and outer Galaxy. Only redistribute the
// in-plane positions selected by the local window, before the light-cone cut.
class GalaxyXieReidLocal final : public GalaxyXie2024 {
 public:
  explicit GalaxyXieReidLocal(const core::Input& input);

  static double localWeight(double projectedDistanceKpc);
  static utils::Vector3d heliocentric(double xxKpc, double yyKpc);

 protected:
  utils::Vector3d get_position(RandomNumberGenerator& rng) const override;
};

}  // namespace gryphon::galaxy
#endif
