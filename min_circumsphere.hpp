#ifndef COUPLED_ALPHA_MIN_CIRCUMSPHERE
#define COUPLED_ALPHA_MIN_CIRCUMSPHERE

#include "common.hpp"
#include "simplex.hpp"

namespace coupled_alpha {

// template<int D>
// Vectord<D>
// partial_lsqst_problem(
//     MatrixType& A,
//     VectorType& b,
//     const Simplex& simplex,
//     const std::vector<Vectord<D>>& coords) {
//   assert(!simplex.empty());

//   const auto& x0 = coords[simplex[0]];
//   double sqnorm_x0 = x0.squaredNorm();
  
//   for (int i = 1; i <= simplex.dim(); ++i) {
//     A.row(i - 1) = (coords[simplex[i]] - x0).transpose();
//     b[i - 1] = 0.5 * (coords[simplex[i]].squaredNorm() - sqnorm_x0);
//   }
  
//   return x0;
// }

template<int D>
std::pair<double, Vectord<D>>
min_circumsphere(const Simplex& simplex, const std::vector<Vectord<D>>& coords) {
  switch (simplex.dim()) {
    case 0:
      return {0.0, coords[simplex[0]]};
    case 1:
      {
        auto& x0 = coords[simplex[0]];
        auto& x1 = coords[simplex[1]];
        return {(x0 - x1).squaredNorm() / 4.0, (x0 + x1) / 2.0};
      }
    case 2:
    case 3:
      {
        Eigen::MatrixXd A(simplex.dim(), D);
        Eigen::VectorXd b(simplex.dim());

        const auto& x0 = coords[simplex[0]];

        // All quantities are computed relative to x0 for translation invariance
        for (int i = 1; i <= simplex.dim(); ++i) {
          const Vectord<D> dx = coords[simplex[i]] - x0;
          A.row(i - 1) = dx.transpose();
          b[i - 1] = 0.5 * dx.squaredNorm();
        }
        
        const Vectord<D> r = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);
        return {r.squaredNorm(), x0 + r};
      }
    default:
      assert(0);
      return {0.0, Vectord<D>::Zero()};
  }
}

template<int D>
struct RelaxedFiltrationValue {
  Vectord<D> center;
  double r, rx, ry;

  static RelaxedFiltrationValue compute(const Simplex& sx, const Simplex& sy,
                                        const std::vector<Vectord<D>>& coords) {
    if (sx.empty()) {
      auto [r, c] = min_circumsphere<D>(sy, coords);
      return {c, r, -1.0, r};
    }
    if (sy.empty()) {
      auto [r, c] = min_circumsphere<D>(sx, coords);
      return {c, r, r, -1.0};
    }

    int M = sx.dim();
    int N = sy.dim();

    if (M == 0 && N == 0) {
      auto [r, c] = min_circumsphere<D>(Simplex{sx[0], sy[0]}, coords);
      return {c, r, r, r};
    }
    
    const auto& x0 = coords[sx[0]];
    const auto& y0 = coords[sy[0]];

    // The linear system A d = b for d = c - origin, where c is the center.
    // All quantities are computed relative to `origin` for translation invariance.
    Eigen::MatrixXd A(M + N, D);
    for (int i = 1; i <= M; ++i)
      A.row(i - 1) = (coords[sx[i]] - x0).transpose();
    for (int i = 1; i <= N; ++i)
      A.row(M + i - 1) = (coords[sy[i]] - y0).transpose();

    auto rhs = [&](const Vectord<D>& origin) {
      Eigen::VectorXd b(M + N);
      const double sqnorm_x0 = (x0 - origin).squaredNorm();
      const double sqnorm_y0 = (y0 - origin).squaredNorm();
      for (int i = 1; i <= M; ++i)
        b[i - 1] = 0.5 * ((coords[sx[i]] - origin).squaredNorm() - sqnorm_x0);
      for (int i = 1; i <= N; ++i)
        b[M + i - 1] = 0.5 * ((coords[sy[i]] - origin).squaredNorm() - sqnorm_y0);
      return b;
    };

    const Vectord<D> cx = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(rhs(x0)) + x0;
    double rxx = (cx - x0).squaredNorm();
    double rxy = (cx - y0).squaredNorm();
    if (rxx >= rxy)
      return {cx, rxx, rxx, rxy};
    
    const Vectord<D> cy = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(rhs(y0)) + y0;
    double ryx = (cy - x0).squaredNorm();
    double ryy = (cy - y0).squaredNorm();
    if (ryy >= ryx)
      return {cy, ryy, ryx, ryy};

    Eigen::MatrixXd Ap(M + N + 1, D);
    Eigen::VectorXd bp(M + N + 1);
    Ap.topRows(M + N) = A;
    bp.head(M + N) = rhs(x0);
    Ap.row(M + N) = (x0 - y0).transpose();
    bp[M + N] = -0.5 * (x0 - y0).squaredNorm();
    const Vectord<D> d = Ap.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(bp);
    double r = d.squaredNorm();
    return {d + x0, r, r, r};
  }
};

} // namespace coupled_alpha

#endif
