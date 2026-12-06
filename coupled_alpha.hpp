#ifndef COUPLED_ALPHA_COUPLED_ALPHA
#define COUPLED_ALPHA_COUPLED_ALPHA

#include <vector>
#include <cstdint>
#include <stdexcept>

#include "common.hpp"
#include "simplex.hpp"
#include "min_circumsphere.hpp"
#include "lifted_delaunay.hpp"

namespace coupled_alpha {

template<int D>
class CoupledAlpha {
 public:
  CoupledAlpha(
      const std::vector<Vectord<D>>& coords,
      const std::vector<uint8_t>& levels):
      coords_(coords), levels_(levels) {}
  
  std::array<std::unordered_map<Simplex, double, SimplexHash>, D + 2> compute() {
    LiftedDelaunay<D> ldelaunay;
    for (size_t i = 0; i < coords_.size(); ++i)
      ldelaunay.insert(coords_[i], levels_[i]);

    if (!ldelaunay.is_full_dimensional()) {
      throw std::invalid_argument(
          "Degenerate pointclouds: one of the pointclouds is empty, "
          "the number of points is too small, or "
          "all points are on a common line or plane");
    }
    
    const auto cells = ldelaunay.cells();
    const auto simplices = CellsToSimpices<D>::compute(cells);

    for (int d = 0; d <= D + 1; ++d) {
      for (const auto& simplex: simplices[d]) {
        auto [sx, sy] = simplex.split(levels_);
        rfvs_[d][simplex] = RelaxedFiltrationValue<D>::compute(sx, sy, coords_);
      }
    }

    std::array<std::unordered_map<Simplex, double, SimplexHash>, D + 2> filtration_values;

    for (int d = D + 1; d >= 1; --d) {
      for (const auto& simplex: simplices[d]) {
        if (filtration_values[d].count(simplex) == 0) {
          filtration_values[d][simplex] = rfvs_[d][simplex].r;
        }

        double rs = filtration_values[d][simplex];
        
        for (const auto& face: simplex.faces()) {
          if (filtration_values[d - 1].count(face) == 1) {
            filtration_values[d - 1][face] = std::min(filtration_values[d - 1][face], rs);
          } else {
            if (!is_coupled_gabriel(face, simplex))
              filtration_values[d - 1][face] = rs;
          }
        }
      }
    }

    for (const auto& s: simplices[0])
      filtration_values[0][s] = 0.0;

    adjust_simplicial_order(filtration_values);

    return filtration_values;
  }
  
  bool is_coupled_gabriel(const Simplex& face, const Simplex& simplex) {
    const auto& rfv = rfvs_[face.dim()][face];
    const uint32_t v = simplex.vertex_not_in(face);
    const double r = (levels_[v] == 0) ? rfv.rx : rfv.ry;

    return (coords_[v] - rfv.center).squaredNorm() >= r;
  }
  
 private:
  const std::vector<Vectord<D>>& coords_;
  const std::vector<uint8_t>& levels_;
  std::array<std::unordered_map<Simplex, RelaxedFiltrationValue<D>, SimplexHash>, D + 2> rfvs_;

  bool isclose(double v1, double v2) {
    return fabs(v1 - v2) <= REL_EPS * std::max(fabs(v1), fabs(v2));
  }
  
  void adjust_simplicial_order(std::array<std::unordered_map<Simplex, double, SimplexHash>, D + 2>& filtration_values) {
    for (int d = 1; d < D + 2; ++d) {
      for (auto& [simplex, value]: filtration_values[d]) {
        for (const auto& face: simplex.faces()) {
          double face_value = filtration_values[d - 1].at(face);
          if (face_value > value) {
            assert(isclose(face_value, value));
            value = face_value;
          }
        }
      }
    }
  }
};

  
} //namespace coupled_alpha


#endif
