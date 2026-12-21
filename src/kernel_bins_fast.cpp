// Memory-bounded distance binning for lean kernel_prep() ----------------------
//
// In lean mode (`bin = TRUE`, `store_cell_data = FALSE`, kernel means only),
// kernel_prep() and kernel_prep_by_group() keep only each point's distance
// bins and its starting kernel means. The general path extracts every buffer
// cell with exactextractr and holds all points' cells until the bins are
// built. These routines instead find each point's buffer cells directly on
// the raster grid and bin them as they are visited, so no point's cells are
// ever stored.
//
// The cell set reproduces exactextractr::exact_extract() on
// sf::st_buffer(point, max_D), which the general path uses. For a projected
// point, GEOS builds a regular 120-gon (30 segments per quadrant) whose
// vertices lie on the circle of radius R = max_D at multiples of 3 degrees.
// exact_extract() returns every cell whose coverage fraction is above zero,
// that is, every cell that shares area with the polygon. A cell is kept when
//   - its nearest point to the survey point lies inside the polygon's
//     inscribed circle (radius a = R cos(pi / 120)), or
//   - its nearest point lies inside the circle of radius R and no edge
//     normal of the polygon separates the cell from the polygon (separating
//     axis test). Cells and polygon are convex, and the x and y axes cannot
//     separate such a cell, so the 120 edge normals decide.
// Within one raster row the kept cells form a single run (the polygon is
// convex), so only the cells at the two ends of a run need the test. Cells
// outside the raster are dropped, as exact_extract() drops them.
//
// Distances are point-to-cell-center Euclidean distances divided by max_D,
// computed in the order fields::rdist() uses. Cell centers follow terra's
// xFromCol() and yFromRow(). Cells are visited row by row from the top and
// left to right within a row, the order in which exact_extract() returns
// them, so every per-bin sum accumulates in the order that
// .msr_build_kernel_bins() and scale_type() use.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

// sf::st_buffer() default for projected points: 30 segments per quadrant.
const int kBufferSides = 120;

struct Grid {
  double xmin, ymax, xres, yres;
  int nrow, ncol;
};

Grid make_grid(const NumericVector& g) {
  if (g.size() != 6) {
    stop("`grid` must be c(xmin, ymax, xres, yres, nrow, ncol).");
  }
  Grid out;
  out.xmin = g[0];
  out.ymax = g[1];
  out.xres = g[2];
  out.yres = g[3];
  out.nrow = static_cast<int>(g[4]);
  out.ncol = static_cast<int>(g[5]);
  if (!(out.xres > 0) || !(out.yres > 0) || out.nrow < 1 || out.ncol < 1 ||
      !std::isfinite(out.xmin) || !std::isfinite(out.ymax)) {
    stop("Invalid raster grid.");
  }
  return out;
}

// Cell centers as terra computes them (xFromCol(), yFromRow()), 0-based.
inline double col_x(const Grid& g, int col) {
  return g.xmin + (col + 0.5) * g.xres;
}
inline double row_y(const Grid& g, int row) {
  return g.ymax - (row + 0.5) * g.yres;
}

// The buffer polygon of radius R and the half sizes of a cell.
struct Buffer {
  double R, R2, a, a2, hx, hy, dtheta, max_offset;
  double nx[kBufferSides], ny[kBufferSides], reach[kBufferSides];
};

Buffer make_buffer(double R, const Grid& g) {
  if (!(R > 0) || !std::isfinite(R)) {
    stop("`max_D` must be a positive number.");
  }
  const double pi = std::acos(-1.0);
  Buffer b;
  b.R = R;
  b.R2 = R * R;
  b.dtheta = 2.0 * pi / kBufferSides;
  b.a = R * std::cos(pi / kBufferSides);
  b.a2 = b.a * b.a;
  b.hx = 0.5 * g.xres;
  b.hy = 0.5 * g.yres;
  // Edge k joins the vertices at angles k and k + 1 times 3 degrees, so its
  // outward normal points at (k + 0.5) times 3 degrees. `reach` is how far the
  // cell extends along that normal from its center.
  for (int k = 0; k < kBufferSides; ++k) {
    double t = (k + 0.5) * b.dtheta;
    b.nx[k] = std::cos(t);
    b.ny[k] = std::sin(t);
    b.reach[k] = b.hx * std::fabs(b.nx[k]) + b.hy * std::fabs(b.ny[k]);
  }
  // A normal separates a cell only if the cell's lowest projection onto it is
  // at least a. That projection is at most |center| cos(angle between the
  // normal and the center's direction), and |center| < R + h for a cell whose
  // nearest point lies within R (h is the half diagonal). So only normals
  // within acos(a / (R + h)) of the center's direction can separate. The small
  // margin covers rounding in atan2() and cos().
  double h = std::sqrt(b.hx * b.hx + b.hy * b.hy);
  b.max_offset = std::acos(std::min(1.0, b.a / (R + h))) + 1e-9;
  return b;
}

// TRUE when an edge normal separates the cell centered at (dx, dy) from the
// polygon centered at the origin.
inline bool separated(double dx, double dy, const Buffer& b) {
  double phi = std::atan2(dy, dx);
  int k_lo = static_cast<int>(std::ceil((phi - b.max_offset) / b.dtheta - 0.5));
  int k_hi = static_cast<int>(std::floor((phi + b.max_offset) / b.dtheta - 0.5));
  if (k_hi - k_lo + 1 >= kBufferSides) {
    k_lo = 0;
    k_hi = kBufferSides - 1;
  }
  for (int k = k_lo; k <= k_hi; ++k) {
    int kk = ((k % kBufferSides) + kBufferSides) % kBufferSides;
    if (dx * b.nx[kk] + dy * b.ny[kk] - b.reach[kk] >= b.a) {
      return true;
    }
  }
  return false;
}

// Does the cell centered at (dx, dy) from the point share area with the
// buffer polygon?
inline bool keep_cell(double dx, double dy, const Buffer& b) {
  double nx = std::max(std::fabs(dx) - b.hx, 0.0);
  double ny = std::max(std::fabs(dy) - b.hy, 0.0);
  double q = nx * nx + ny * ny;
  if (q >= b.R2) return false;  // nearest point outside the polygon's circle
  if (q < b.a2) return true;    // nearest point inside the inscribed circle
  return !separated(dx, dy, b);
}

// Rows that can hold kept cells for a point at y = py (clipped to the raster).
// Returns false when there are none.
inline bool row_range(const Grid& g, const Buffer& b, double py, int& r0,
                      int& r1) {
  double top = std::floor((g.ymax - (py + b.R + b.hy)) / g.yres - 0.5) - 1.0;
  double bottom = std::ceil((g.ymax - (py - b.R - b.hy)) / g.yres - 0.5) + 1.0;
  if (!(bottom >= 0) || !(top <= g.nrow - 1)) return false;
  r0 = top < 0 ? 0 : static_cast<int>(top);
  r1 = bottom > g.nrow - 1 ? g.nrow - 1 : static_cast<int>(bottom);
  return r0 <= r1;
}

// The run [c0, c1] of kept cells in one row whose center lies dy from the
// point (clipped to the raster). Returns false when the row has none.
inline bool kept_run(const Grid& g, const Buffer& b, double px, double dy,
                     int& c0, int& c1) {
  double ny = std::max(std::fabs(dy) - b.hy, 0.0);
  if (ny >= b.R) return false;
  // Cells meeting the circle have |dx| < half. Start from a range that is
  // safely wider, then trim each end to its first kept cell.
  double half = std::sqrt(b.R2 - ny * ny) + b.hx;
  double lo_d = std::floor((px - half - g.xmin) / g.xres - 0.5) - 1.0;
  double hi_d = std::ceil((px + half - g.xmin) / g.xres - 0.5) + 1.0;
  if (!(hi_d >= 0) || !(lo_d <= g.ncol - 1)) return false;
  int lo = lo_d < 0 ? 0 : static_cast<int>(lo_d);
  int hi = hi_d > g.ncol - 1 ? g.ncol - 1 : static_cast<int>(hi_d);
  while (lo <= hi && !keep_cell(col_x(g, lo) - px, dy, b)) ++lo;
  while (hi >= lo && !keep_cell(col_x(g, hi) - px, dy, b)) --hi;
  if (lo > hi) return false;
  c0 = lo;
  c1 = hi;
  return true;
}

// Signed gap between the cell centered at (dx, dy) from the point and the
// buffer polygon along their best separating axis (the x and y axes and the
// 120 edge normals): positive when they are disjoint, zero when they only
// touch, and negative when they share area. keep_cell() is the test
// separation() < 0, and |separation()| is how far the cell is from
// changing sides.
inline double separation(double dx, double dy, const Buffer& b) {
  double s = std::max(std::fabs(dx) - b.hx, std::fabs(dy) - b.hy) - b.R;
  for (int k = 0; k < kBufferSides; ++k) {
    s = std::max(s, dx * b.nx[k] + dy * b.ny[k] - b.reach[k] - b.a);
  }
  return s;
}

// Point-to-cell-center distance divided by max_D, in the order of
// fields::rdist(): squared x difference, plus squared y difference, root.
inline double scaled_distance(double px, double py, double cx, double cy,
                              double R) {
  double tx = px - cx;
  double s = tx * tx;
  double ty = py - cy;
  s += ty * ty;
  return std::sqrt(s) / R;
}

// The bin of d as .bincode(d, breaks, right = TRUE, include.lowest = TRUE)
// assigns it: breaks[b] < d <= breaks[b + 1], with d == breaks[0] in the
// first bin. Returns -1 outside the breaks. The guess assumes equal widths
// (truncation is the floor for d >= 0) and the loops correct it against the
// actual breaks.
inline int bin_of(double d, const double* br, int nb, double inv_width) {
  if (!(d >= br[0]) || d > br[nb]) return -1;
  const double guess = d * inv_width;
  int b = guess < nb - 1 ? static_cast<int>(guess) : nb - 1;
  while (b > 0 && d <= br[b]) --b;
  while (b < nb - 1 && d > br[b + 1]) ++b;
  return b;
}

// R's x^y for a scalar exponent, with the special cases of R_pow().
inline double r_pow(double x, double y) {
  if (y == 2.0) return x * x;
  if (x == 1.0 || y == 0.0) return 1.0;
  if (x == 0.0) return y > 0.0 ? 0.0 : (y < 0.0 ? R_PosInf : y);
  return std::pow(x, y);
}

// Kernel weights as .msr_kernel_shape_weight() computes them.
// kernel: 0 gaussian, 1 exp, 2 fixed, 3 expow.
inline double kernel_weight(double d, double sigma, double shape, int kernel) {
  switch (kernel) {
  case 0:
    return std::exp(-(d * d) / (2.0 * sigma * sigma));
  case 1:
    return std::exp(-d / sigma);
  case 2:
    return d < sigma ? 1.0 : 0.0;
  default:
    return std::exp(-r_pow(d / sigma, shape));
  }
}

}  // namespace

// Geometry-only pass: the largest scaled distance and the number of kept
// cells for each point, without reading raster values. kernel_prep() takes
// the bin breaks from the largest distance over all points, or, under
// bin_domain = "envelope", checks that distance against the declared
// envelope, so the breaks are fixed before any point is binned.
// [[Rcpp::export]]
List msr_fast_bins_extent_cpp(NumericVector px, NumericVector py,
                              NumericVector grid, double max_D) {
  Grid g = make_grid(grid);
  Buffer b = make_buffer(max_D, g);
  const int n = px.size();
  if (py.size() != n) stop("`px` and `py` must have the same length.");
  NumericVector max_d(n), n_cells(n);
  for (int i = 0; i < n; ++i) {
    if ((i & 255) == 0) checkUserInterrupt();
    const double x = px[i], y = py[i];
    double m = 0.0, count = 0.0;
    int r0, r1;
    if (std::isfinite(x) && std::isfinite(y) && row_range(g, b, y, r0, r1)) {
      for (int r = r0; r <= r1; ++r) {
        const double cy = row_y(g, r);
        int c0, c1;
        if (!kept_run(g, b, x, cy - y, c0, c1)) continue;
        count += c1 - c0 + 1;
        // Distance grows with |dx| along a row, so a run's farthest cell is
        // one of its two ends.
        m = std::max(m, scaled_distance(x, y, col_x(g, c0), cy, max_D));
        m = std::max(m, scaled_distance(x, y, col_x(g, c1), cy, max_D));
      }
    }
    max_d[i] = count > 0 ? m : NA_REAL;
    n_cells[i] = count;
  }
  return List::create(_["max_d"] = max_d, _["n_cells"] = n_cells);
}

// Kept cells of one point as terra cell numbers (1-based), in the order the
// binning pass visits them. Used to check the cell rule against
// exactextractr::exact_extract().
// [[Rcpp::export]]
IntegerVector msr_fast_bins_cells_cpp(double px, double py, NumericVector grid,
                                      double max_D) {
  Grid g = make_grid(grid);
  Buffer b = make_buffer(max_D, g);
  std::vector<int> cells;
  int r0, r1;
  if (std::isfinite(px) && std::isfinite(py) && row_range(g, b, py, r0, r1)) {
    for (int r = r0; r <= r1; ++r) {
      int c0, c1;
      if (!kept_run(g, b, px, row_y(g, r) - py, c0, c1)) continue;
      for (int c = c0; c <= c1; ++c) cells.push_back(r * g.ncol + c + 1);
    }
  }
  return wrap(cells);
}

// How close the cell rule of one point comes to a tie: the smallest
// |separation()| of the cells around its buffer, in map units. A cell that
// only touches the polygon, or overlaps it by a sliver, gives a margin near
// zero, and then floating-point rounding in GEOS and exactextractr decides
// whether exact_extract() returns it. Along a row, separation() is convex
// and even about the point, so the closest cells of a row are the two ends
// of its kept run and their outer neighbors, or, in a row without kept
// cells, the cell nearest the point. Rows beyond row_range() lie at least a
// cell away from the polygon.
//
// `exact_x` says that the raster's x sides, the radius, and px are exact in
// binary (binary_exact()). GEOS then puts the polygon's vertex at angle 0
// exactly at x = px + R and every other vertex at a smaller x (likewise on
// the left at px - R), so a cell on or beyond x = px +- R shares no area with
// the polygon. The engine and exact_extract() both drop such a cell with no
// rounding involved (for example at points on vertical cell sides with max_D
// a multiple of the cell size), so it is left out of the margin. `exact_y`
// does the same along y.
static double point_margin(double px, double py, const Grid& g, const Buffer& b,
                           bool exact_x, bool exact_y) {
  double margin = R_PosInf;
  int r0, r1;
  if (!std::isfinite(px) || !std::isfinite(py) || !row_range(g, b, py, r0, r1)) {
    return margin;
  }
  // The raster column nearest the point.
  double pc_d = std::floor((px - g.xmin) / g.xres);
  int pc = pc_d < 0 ? 0 : (pc_d > g.ncol - 1 ? g.ncol - 1 : static_cast<int>(pc_d));
  for (int r = r0; r <= r1; ++r) {
    const double dy = row_y(g, r) - py;
    int c0, c1, n_check;
    int check[4];
    if (kept_run(g, b, px, dy, c0, c1)) {
      check[0] = c0 - 1;
      check[1] = c0;
      check[2] = c1;
      check[3] = c1 + 1;
      n_check = 4;
    } else {
      check[0] = pc - 1;
      check[1] = pc;
      check[2] = pc + 1;
      n_check = 3;
    }
    for (int j = 0; j < n_check; ++j) {
      const int c = check[j];
      if (c < 0 || c > g.ncol - 1) continue;
      const double dx = col_x(g, c) - px;
      if ((exact_x && std::fabs(dx) - b.hx - b.R >= 0) ||
          (exact_y && std::fabs(dy) - b.hy - b.R >= 0)) {
        continue;
      }
      margin = std::min(margin, std::fabs(separation(dx, dy, b)));
    }
  }
  return margin;
}

// Is v a multiple of 2^-20 below 2^27 in magnitude? For coordinates, cell
// sizes, and radii of this kind, the cell sides and centers, the offsets of
// cells from a point, their gaps |dx| - hx - R, and GEOS's axis vertices
// (px + R and so on) need at most 50 significant bits, so none of them is
// rounded. Whole numbers and halves qualify; 30.48 and 0.1 do not.
inline bool binary_exact(double v) {
  const double s = std::ldexp(v, 20);
  return std::fabs(v) < 134217728.0 && s == std::floor(s);
}

// The margin of each point (see point_margin()), in map units.
// [[Rcpp::export]]
NumericVector msr_fast_bins_margin_cpp(NumericVector x, NumericVector y,
                                       NumericVector grid, double max_D) {
  Grid g = make_grid(grid);
  Buffer b = make_buffer(max_D, g);
  const R_xlen_t n = x.size();
  if (y.size() != n) stop("`x` and `y` must have the same length.");
  // The radius and the raster's sides along each axis, exact in binary.
  const bool exact_gx = binary_exact(b.R) && binary_exact(g.xmin) &&
    binary_exact(g.xres) && binary_exact(g.xmin + g.ncol * g.xres);
  const bool exact_gy = binary_exact(b.R) && binary_exact(g.ymax) &&
    binary_exact(g.yres) && binary_exact(g.ymax - g.nrow * g.yres);
  NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    out[i] = point_margin(x[i], y[i], g, b, exact_gx && binary_exact(x[i]),
                          exact_gy && binary_exact(y[i]));
  }
  return out;
}

// Binning pass over the points of one raster window.
//
// values     : window cells x raster layers, cells in row-major order, as
//              terra::values(x, row, nrows, col, ncols, mat = TRUE) returns.
// window     : c(first row, first column, rows, columns), 0-based in the
//              raster grid.
// grid       : c(xmin, ymax, xres, yres, nrow, ncol) of the raster.
// px, py     : coordinates of the points binned against this window.
// breaks     : bin breaks, as .msr_build_kernel_bins() builds them.
// src_cols   : 0-based columns of `values` to bin (one per source layer).
// cov_cols   : 0-based column of `values` for each starting kernel mean.
// cov_group  : 0-based weight group of each kernel mean. Means with equal
//              sigma and shape share a group, so their weights are computed
//              once per cell.
// group_sigma, group_shape: scaled sigma and shape of each group.
// kernel     : 0 gaussian, 1 exp, 2 fixed, 3 expow.
// keep_cells : 0 returns the bins and means only (lean preparation). 1 also
//              returns each point's cells as the full preparation stores
//              them: distances (`d`) and a cells x layers value matrix with
//              every layer of `values` (`v`, column names `layer_names`),
//              plus the count of nonzero values, NA included (`nnz`). 2 also
//              returns the terra cell numbers (`cell`, double, as
//              exact_extract(include_cell = TRUE) gives them).
// layer_names: names of the columns of `values`.
//
// Returns, for the points in order, the finite-value sums and counts by bin
// (`vsum`, `csum`: points x (nbins * sources), source s in columns
// s * nbins + 0, ..., s * nbins + nbins - 1), the distance sums and the cell
// counts by bin (`dsum`, double, and `dcnt`, integer: points x nbins, every
// kept cell), the numerators and denominators of the starting kernel means
// (`num`, `den`: points x means; finite cells only), and the kept cells per
// point (`n_cells`). The kernel-mean sums accumulate in long double, as R's
// sum() does, so each mean equals scale_type()'s dense calculation.
// [[Rcpp::export]]
List msr_fast_bins_tile_cpp(NumericMatrix values, IntegerVector window,
                            NumericVector grid, double max_D,
                            NumericVector px, NumericVector py,
                            NumericVector breaks, IntegerVector src_cols,
                            IntegerVector cov_cols, IntegerVector cov_group,
                            NumericVector group_sigma,
                            NumericVector group_shape, int kernel,
                            int keep_cells, CharacterVector layer_names) {
  Grid g = make_grid(grid);
  Buffer b = make_buffer(max_D, g);
  if (window.size() != 4) stop("`window` must have four elements.");
  const int w_r0 = window[0], w_c0 = window[1];
  const int w_nr = window[2], w_nc = window[3];
  const R_xlen_t w_cells = static_cast<R_xlen_t>(w_nr) * w_nc;
  if (values.nrow() != w_cells) stop("`values` does not match `window`.");
  const int n = px.size();
  if (py.size() != n) stop("`px` and `py` must have the same length.");
  const int nb = breaks.size() - 1;
  if (nb < 1) stop("`breaks` must have at least two values.");
  const int n_src = src_cols.size();
  const int n_cov = cov_cols.size();
  const int n_grp = group_sigma.size();
  if (cov_group.size() != n_cov || group_shape.size() != n_grp) {
    stop("Kernel-mean groups are inconsistent.");
  }
  for (int s = 0; s < n_src; ++s) {
    if (src_cols[s] < 0 || src_cols[s] >= values.ncol()) stop("Invalid `src_cols`.");
  }
  for (int k = 0; k < n_cov; ++k) {
    if (cov_cols[k] < 0 || cov_cols[k] >= values.ncol() ||
        cov_group[k] < 0 || cov_group[k] >= n_grp) {
      stop("Invalid `cov_cols` or `cov_group`.");
    }
  }
  if (keep_cells < 0 || keep_cells > 2) stop("`keep_cells` must be 0, 1, or 2.");
  const int n_lyr = values.ncol();
  if (keep_cells > 0 && layer_names.size() != n_lyr) {
    stop("`layer_names` must name every column of `values`.");
  }

  const double* br = REAL(breaks);
  const double inv_width = 1.0 / br[1];
  const double* val = REAL(values);

  NumericMatrix vsum(n, nb * n_src), csum(n, nb * n_src), dsum(n, nb);
  NumericMatrix num(n, n_cov), den(n, n_cov);
  IntegerMatrix dcnt(n, nb);
  NumericVector n_cells(n);
  // Cell data, only when the full preparation stores them.
  List d_out(keep_cells > 0 ? n : 0), v_out(keep_cells > 0 ? n : 0);
  List cell_out(keep_cells > 1 ? n : 0);
  NumericVector nnz_out(keep_cells > 0 ? n : 0);

  std::vector<double> lv(static_cast<size_t>(nb) * n_src);
  std::vector<double> lc(static_cast<size_t>(nb) * n_src);
  std::vector<double> ld(nb);
  std::vector<int> lk(nb);
  std::vector<long double> snum(n_cov), sden(n_cov);
  std::vector<double> run_d, run_w;
  std::vector<int> run_b;
  // The kept run of each buffer row: row, first column, last column.
  std::vector<int> runs;

  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0) checkUserInterrupt();
    const double x = px[i], y = py[i];
    std::fill(lv.begin(), lv.end(), 0.0);
    std::fill(lc.begin(), lc.end(), 0.0);
    std::fill(ld.begin(), ld.end(), 0.0);
    std::fill(lk.begin(), lk.end(), 0);
    std::fill(snum.begin(), snum.end(), 0.0L);
    std::fill(sden.begin(), sden.end(), 0.0L);
    double count = 0.0;

    // Find the buffer's runs first, so the cell outputs can be allocated at
    // their final size. Runs are then visited in the same order (rows from
    // the top, columns from the left), so every sum accumulates as before.
    runs.clear();
    R_xlen_t n_kept = 0;
    int r0, r1;
    if (std::isfinite(x) && std::isfinite(y) && row_range(g, b, y, r0, r1)) {
      for (int r = r0; r <= r1; ++r) {
        int c0, c1;
        if (!kept_run(g, b, x, row_y(g, r) - y, c0, c1)) continue;
        if (r < w_r0 || r >= w_r0 + w_nr || c0 < w_c0 || c1 >= w_c0 + w_nc) {
          stop("Internal error: a buffer extends beyond its raster window.");
        }
        runs.push_back(r);
        runs.push_back(c0);
        runs.push_back(c1);
        n_kept += c1 - c0 + 1;
      }
    }
    NumericVector d_i, cell_i;
    NumericMatrix v_i;
    double* d_ptr = nullptr;
    double* v_ptr = nullptr;
    double* cell_ptr = nullptr;
    if (keep_cells > 0) {
      d_i = NumericVector(no_init(n_kept));
      v_i = NumericMatrix(no_init(n_kept, n_lyr));
      v_i.attr("dimnames") = List::create(R_NilValue, layer_names);
      d_ptr = REAL(d_i);
      v_ptr = REAL(v_i);
      if (keep_cells > 1) {
        cell_i = NumericVector(no_init(n_kept));
        cell_ptr = REAL(cell_i);
      }
    }
    R_xlen_t pos = 0;
    double nonzero = 0.0;

    const int n_runs = static_cast<int>(runs.size() / 3);
    for (int q = 0; q < n_runs; ++q) {
      const int r = runs[3 * q], c0 = runs[3 * q + 1], c1 = runs[3 * q + 2];
      const double cy = row_y(g, r);
      const int len = c1 - c0 + 1;
      count += len;
      run_d.resize(len);
      run_b.resize(len);
      // Distances and bins of the run; distance sums and counts include
      // cells with missing values, as in .msr_build_kernel_bins().
      for (int j = 0; j < len; ++j) {
        const double d = scaled_distance(x, y, col_x(g, c0 + j), cy, max_D);
        const int bb = bin_of(d, br, nb, inv_width);
        run_d[j] = d;
        run_b[j] = bb;
        if (bb >= 0) {
          ld[bb] += d;
          lk[bb] += 1;
        }
      }
      const R_xlen_t first = static_cast<R_xlen_t>(r - w_r0) * w_nc + (c0 - w_c0);
      // The run's cells as exact_extract() returns them: distances, every
      // layer's values, and 1-based cell numbers.
      if (keep_cells > 0) {
        std::copy(run_d.begin(), run_d.end(), d_ptr + pos);
        for (int l = 0; l < n_lyr; ++l) {
          const double* src = val + first + static_cast<R_xlen_t>(l) * w_cells;
          double* dst = v_ptr + pos + static_cast<R_xlen_t>(l) * n_kept;
          for (int j = 0; j < len; ++j) {
            dst[j] = src[j];
            if (!(src[j] == 0.0)) nonzero += 1.0;
          }
        }
        if (keep_cells > 1) {
          const double row_start = static_cast<double>(r) * g.ncol + 1.0;
          for (int j = 0; j < len; ++j) cell_ptr[pos + j] = row_start + (c0 + j);
        }
        pos += len;
      }
      // Finite-value sums and counts by bin for each source layer.
      for (int s = 0; s < n_src; ++s) {
        const double* v = val + first + static_cast<R_xlen_t>(src_cols[s]) * w_cells;
        double* lvs = lv.data() + static_cast<size_t>(s) * nb;
        double* lcs = lc.data() + static_cast<size_t>(s) * nb;
        for (int j = 0; j < len; ++j) {
          const double vj = v[j];
          const int bb = run_b[j];
          if (bb >= 0 && std::isfinite(vj)) {
            lvs[bb] += vj;
            lcs[bb] += 1.0;
          }
        }
      }
      // Starting kernel means: weights once per group, then the sums of
      // each mean over its finite cells.
      run_w.resize(len);
      for (int gi = 0; gi < n_grp; ++gi) {
        const double sig = group_sigma[gi], shp = group_shape[gi];
        for (int j = 0; j < len; ++j) {
          run_w[j] = kernel_weight(run_d[j], sig, shp, kernel);
        }
        for (int k = 0; k < n_cov; ++k) {
          if (cov_group[k] != gi) continue;
          const double* v = val + first + static_cast<R_xlen_t>(cov_cols[k]) * w_cells;
          long double sn = snum[k], sd = sden[k];
          for (int j = 0; j < len; ++j) {
            const double vj = v[j];
            if (std::isfinite(vj)) {
              const double wj = run_w[j];
              const double prod = wj * vj;
              sn += prod;
              sd += wj;
            }
          }
          snum[k] = sn;
          sden[k] = sd;
        }
      }
    }

    for (int s = 0; s < n_src; ++s) {
      for (int bb = 0; bb < nb; ++bb) {
        const size_t idx = static_cast<size_t>(s) * nb + bb;
        vsum(i, s * nb + bb) = lv[idx];
        csum(i, s * nb + bb) = lc[idx];
      }
    }
    for (int bb = 0; bb < nb; ++bb) {
      dsum(i, bb) = ld[bb];
      dcnt(i, bb) = lk[bb];
    }
    for (int k = 0; k < n_cov; ++k) {
      num(i, k) = static_cast<double>(snum[k]);
      den(i, k) = static_cast<double>(sden[k]);
    }
    n_cells[i] = count;
    if (keep_cells > 0) {
      d_out[i] = d_i;
      v_out[i] = v_i;
      nnz_out[i] = nonzero;
      if (keep_cells > 1) cell_out[i] = cell_i;
    }
  }

  List out = List::create(_["vsum"] = vsum, _["csum"] = csum, _["dsum"] = dsum,
                          _["dcnt"] = dcnt, _["num"] = num, _["den"] = den,
                          _["n_cells"] = n_cells);
  if (keep_cells > 0) {
    out["d"] = d_out;
    out["v"] = v_out;
    out["nnz"] = nnz_out;
    if (keep_cells > 1) out["cell"] = cell_out;
  }
  return out;
}

// Column sums accumulated row by row in double, the order in which
// .msr_build_kernel_bins() pools each point's distance sums.
// [[Rcpp::export]]
NumericVector msr_fast_bins_pool_cpp(NumericMatrix x) {
  const int n = x.nrow(), m = x.ncol();
  NumericVector out(m);
  for (int j = 0; j < m; ++j) {
    double acc = 0.0;
    const double* col = &x(0, j);
    for (int i = 0; i < n; ++i) acc += col[i];
    out[j] = acc;
  }
  return out;
}
