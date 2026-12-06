#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

#include "coupled_alpha.hpp"

using namespace coupled_alpha;

template<int D>
using FiltrationValues = std::array<std::unordered_map<Simplex, double, SimplexHash>, D + 2>;

template<int D>
FiltrationValues<D> compute(const std::vector<Vectord<D>>& coords,
                            const std::vector<uint8_t>& levels) {
  CoupledAlpha<D> coupled_alpha(coords, levels);
  return coupled_alpha.compute();
}

// Filtration values should be multiplied by scale^2 and should be unchanged
// by translation when the pointcloud is scaled and translated.
template<int D>
void test_scale_and_translation(double scale, double offset, unsigned seed) {
  const int NUM_POINTS = 60;
  const double RTOL = 1e-6;

  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);

  std::vector<Vectord<D>> coords, transformed_coords;
  std::vector<uint8_t> levels;

  for (int i = 0; i < NUM_POINTS; ++i) {
    Vectord<D> coord;
    for (int k = 0; k < D; ++k)
      coord[k] = uniform(rng);
    coords.push_back(coord);
    transformed_coords.push_back(scale * coord + Vectord<D>::Constant(offset));
    levels.push_back(i % 2);
  }

  const auto expected = compute<D>(coords, levels);
  const auto actual = compute<D>(transformed_coords, levels);

  for (int d = 0; d <= D + 1; ++d) {
    if (expected[d].size() != actual[d].size()) {
      std::cout << "D=" << D << " scale=" << scale << " offset=" << offset
                << ": the number of " << d << "-simplices differs" << std::endl;
      std::exit(1);
    }

    for (const auto& [simplex, value]: expected[d]) {
      const double expected_value = value * scale * scale;
      const double actual_value = actual[d].at(simplex);
      if (std::fabs(expected_value - actual_value) > RTOL * expected_value) {
        std::cout << "D=" << D << " scale=" << scale << " offset=" << offset
                  << " " << simplex
                  << " Expected: " << expected_value
                  << ", Actual: " << actual_value << std::endl;
        std::exit(1);
      }
    }
  }
}

template<int D>
bool throws_invalid_argument(const std::vector<Vectord<D>>& coords,
                             const std::vector<uint8_t>& levels) {
  try {
    compute<D>(coords, levels);
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

static void check(bool cond, const char* message) {
  if (!cond) {
    std::cout << "Failed: " << message << std::endl;
    std::exit(1);
  }
}

// std::invalid_argument should be thrown when the lifted points do not span
// the (D+1)-dimensional space.
void test_degenerate_pointclouds() {
  using V2 = Eigen::Vector2d;
  using V3 = Eigen::Vector3d;

  check(throws_invalid_argument<2>({}, {}), "2D: no points");
  check(throws_invalid_argument<2>({V2{0, 0}, V2{1, 0}, V2{0.3, 0.9}}, {0, 0, 0}),
        "2D: Y is empty");
  check(throws_invalid_argument<2>({V2{0, 0}, V2{1, 0}, V2{0.3, 0.9}}, {1, 1, 1}),
        "2D: X is empty");
  check(throws_invalid_argument<2>({V2{0, 0}, V2{1, 0}, V2{0.4, 0.3}}, {0, 0, 1}),
        "2D: too few points");
  check(throws_invalid_argument<2>(
            {V2{0, 0}, V2{1, 0}, V2{2, 0}, V2{0.5, 0}, V2{3, 0}}, {0, 0, 0, 1, 1}),
        "2D: all points are collinear");
  check(throws_invalid_argument<3>(
            {V3{0, 0, 0}, V3{1, 0, 0}, V3{0, 1, 0}, V3{0.5, 0.2, 0}, V3{3, 0.3, 0}},
            {0, 0, 0, 1, 1}),
        "3D: all points are coplanar");

  check(!throws_invalid_argument<2>({V2{0, 0}, V2{1, 0}, V2{0.3, 0.9}, V2{0.4, 0.3}},
                                    {0, 0, 0, 1}),
        "2D: Y is a single point");
  check(!throws_invalid_argument<2>(
            {V2{0, 0}, V2{1, 0}, V2{2, 0}, V2{0.5, 0.7}, V2{3, 0.2}, V2{1.5, -1}},
            {0, 0, 0, 1, 1, 1}),
        "2D: only X is collinear");
}

int main(int argc, char** argv) {
  test_degenerate_pointclouds();

  for (unsigned seed = 0; seed < 3; ++seed) {
    for (double scale: {1e-5, 1e-3, 1.0, 1e3, 1e5}) {
      test_scale_and_translation<2>(scale, 0.0, seed);
      test_scale_and_translation<3>(scale, 0.0, seed);
    }
    for (double offset: {1e3, -1e4}) {
      test_scale_and_translation<2>(1.0, offset, seed);
      test_scale_and_translation<3>(1.0, offset, seed);
    }
    test_scale_and_translation<2>(1e-3, 10.0, seed);
    test_scale_and_translation<3>(1e3, 1e5, seed);
  }

  return 0;
}
