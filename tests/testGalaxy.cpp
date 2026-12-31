#include <algorithm>
#include <cmath>
#include <vector>

#include "gryphon.h"
#include "gryphon/galaxy/XieReidLocal.h"
#include "gtest/gtest.h"

namespace gryphon {
namespace {

core::Input makeGalaxyTestInput(SpiralModel model) {
  core::Input in;
  in.set_spiralModel(model);
  in.set_maxtime(0.05 * cgs::Myr);
  in.set_rate(1.0 / 50.0 / cgs::year);
  return in;
}

void expectPhysicalEvents(const core::Events& events, double maxTime) {
  ASSERT_FALSE(events.empty());
  for (const auto& event : events) {
    ASSERT_NE(event, nullptr);
    EXPECT_GT(event->age, 0.0);
    EXPECT_LE(event->age, maxTime);
    EXPECT_TRUE(std::isfinite(event->pos.getX()));
    EXPECT_TRUE(std::isfinite(event->pos.getY()));
    EXPECT_TRUE(std::isfinite(event->pos.getZ()));
    EXPECT_LE(event->pos.getModule(), cgs::c_light * event->age * (1.0 + 1e-12));
  }
}

}  // namespace

TEST(GalaxyFactory, CreatesSupportedModels) {
  for (const auto model :
       {SpiralModel::Uniform, SpiralModel::Jelly, SpiralModel::Steiman2010,
        SpiralModel::Xie2024, SpiralModel::XieReidLocal}) {
    core::Input in = makeGalaxyTestInput(model);
    auto galaxyModel = galaxy::makeGalaxy(in);
    EXPECT_NE(galaxyModel, nullptr);
  }
}

TEST(GalaxyFactory, RejectsUnsupportedModels) {
  for (const auto model : {SpiralModel::Faucher2006, SpiralModel::Vallee2008}) {
    core::Input in = makeGalaxyTestInput(model);
    EXPECT_THROW(galaxy::makeGalaxy(in), std::invalid_argument);
  }
}

TEST(GalaxyGeneration, SupportedModelsProducePhysicalEvents) {
  for (const auto model :
       {SpiralModel::Uniform, SpiralModel::Jelly, SpiralModel::Steiman2010,
        SpiralModel::Xie2024, SpiralModel::XieReidLocal}) {
    core::Input in = makeGalaxyTestInput(model);
    RandomNumberGenerator rng(2026);
    auto galaxyModel = galaxy::makeGalaxy(in);
    galaxyModel->generate(rng, false);

    const auto& events = galaxyModel->get_events();
    expectPhysicalEvents(events, in.max_time());

    if (model == SpiralModel::Uniform) {
      for (const auto& event : events) {
        EXPECT_DOUBLE_EQ(event->pos.getZ(), 0.0);
      }
    }
  }
}

TEST(GalaxyGeneration, RegenerateWithSameSeedProducesSameSequence) {
  core::Input in = makeGalaxyTestInput(SpiralModel::Jelly);
  auto galaxyModel = galaxy::makeGalaxy(in);

  RandomNumberGenerator rng1(77);
  galaxyModel->generate(rng1, false);
  const auto firstRunSize = galaxyModel->size();
  ASSERT_GT(firstRunSize, 0u);

  std::vector<double> ages;
  std::vector<utils::Vector3d> positions;
  const auto& firstEvents = galaxyModel->get_events();
  const size_t sampleCount = std::min<size_t>(10, firstEvents.size());
  ages.reserve(sampleCount);
  positions.reserve(sampleCount);
  for (size_t i = 0; i < sampleCount; ++i) {
    ages.push_back(firstEvents[i]->age);
    positions.push_back(firstEvents[i]->pos);
  }

  RandomNumberGenerator rng2(77);
  galaxyModel->generate(rng2, false);
  const auto& secondEvents = galaxyModel->get_events();

  ASSERT_EQ(secondEvents.size(), firstRunSize);
  for (size_t i = 0; i < sampleCount; ++i) {
    EXPECT_DOUBLE_EQ(secondEvents[i]->age, ages[i]);
    EXPECT_DOUBLE_EQ(secondEvents[i]->pos.getX(), positions[i].getX());
    EXPECT_DOUBLE_EQ(secondEvents[i]->pos.getY(), positions[i].getY());
    EXPECT_DOUBLE_EQ(secondEvents[i]->pos.getZ(), positions[i].getZ());
  }
}

TEST(LocalMaserArms, PlacementAndTaper) {
  using Arms = galaxy::GalaxyXieReidLocal;
  EXPECT_DOUBLE_EQ(Arms::heliocentric(0., 8.12).getModule(), 0.);
  // Endpoint of the Local Arm spur closest to the Sun in the released table.
  auto p = Arms::heliocentric(2.071240664, 6.947838665);
  EXPECT_NEAR(-p.x / cgs::kpc, 1.172161335, 1e-10);
  EXPECT_NEAR(-p.y / cgs::kpc, 2.071240664, 1e-10);
  EXPECT_DOUBLE_EQ(Arms::localWeight(0.), 1.);
  EXPECT_DOUBLE_EQ(Arms::localWeight(2.5), 1.);
  EXPECT_NEAR(Arms::localWeight(3.), .5, 1e-14);
  EXPECT_DOUBLE_EQ(Arms::localWeight(3.5), 0.);
  EXPECT_DOUBLE_EQ(Arms::localWeight(7.), 0.);
  auto in = makeGalaxyTestInput(SpiralModel::XieReidLocal);
  in.set_galaxyRadius(10. * cgs::kpc);
  EXPECT_THROW(galaxy::makeGalaxy(in), std::invalid_argument);
}

TEST(LocalMaserArms, OnlyRedistributesLocalEvents) {
  const auto base = galaxy::makeGalaxy(makeGalaxyTestInput(SpiralModel::Xie2024));
  const auto variant = galaxy::makeGalaxy(makeGalaxyTestInput(SpiralModel::XieReidLocal));
  size_t changed = 0, near = 0;
  // Pair the initial Xie draw by resetting each random stream per trial.
  RandomNumberGenerator a(0), b(0), c(0);
  for (size_t seed = 0; seed < 10000; ++seed) {
    a.reseed(seed);
    b.reseed(seed);
    c.reseed(seed);
    const auto x = base->sample_position(a);
    const auto y = variant->sample_position(b);
    const auto repeat = variant->sample_position(c);
    EXPECT_EQ(y.getDistanceTo(repeat), 0.);
    EXPECT_EQ(x.z, y.z);
    EXPECT_GE(y.getModule(), cgs::pc);
    if (x.getDistanceTo(y) > 0.) {
      ++changed;
      EXPECT_LT(x.getR(), 3.5 * cgs::kpc);
      EXPECT_LT(y.getR(), 3.5 * cgs::kpc);
    }
    if (x.getR() < 2.5 * cgs::kpc) {
      ++near;
      EXPECT_GT(x.getDistanceTo(y), 0.);
    }
  }
  EXPECT_GT(near, 200u);
  EXPECT_GT(changed, near);
  EXPECT_LT(changed, 800u);
}

}  // namespace gryphon
