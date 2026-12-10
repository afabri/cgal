// locate(): every result checked with the exact predicates, on queries where
// the inexact walk which precedes the exact one guesses wrong (points on
// edges, next to vertices, just outside the convex hull), from random start
// faces, the infinite ones included.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>
#include <CGAL/boost/graph/helpers.h>
#include "test_itr_utilities.h"

#include <iostream>
#include <random>
#include <vector>

// The result `lr` of locating `p` is right.
template <class T, class P>
void check_locate(const T& tr, const P& p, const CGAL::Locate_result<typename T::face_descriptor, typename T::Offset>& lr)
{
  using CGAL::ccw; using CGAL::cw;
  const auto f = lr.face;
  const auto bare = [&](const typename T::Point& x) { return tr.geom_traits().construct_point_2_object()(x); };
  const auto q = bare(p);
  switch(lr.type) {
  case CGAL::Locate_type::FACE:
    CHECK(!is_infinite(f, tr));
    for(int i = 0; i < 3; ++i)
      CHECK(CGAL::orientation(bare(point(f, ccw(i), tr)), bare(point(f, cw(i), tr)), q) == CGAL::LEFT_TURN);
    break;
  case CGAL::Locate_type::EDGE: {
    const auto a = bare(point(f, ccw(lr.index), tr)), b = bare(point(f, cw(lr.index), tr));
    CHECK(!is_infinite(vertex(f, ccw(lr.index), tr), tr) && !is_infinite(vertex(f, cw(lr.index), tr), tr));
    CHECK(test_itr::strictly_inside(test_itr::Seg<std::decay_t<decltype(q)>>{ a, b }, std::decay_t<decltype(q)>(q)));
    break;
  }
  case CGAL::Locate_type::VERTEX:
    CHECK(!is_infinite(vertex(f, lr.index, tr), tr) && bare(point(vertex(f, lr.index, tr), tr)) == q);
    break;
  case CGAL::Locate_type::OUTSIDE_CONVEX_HULL: {
    // the infinite face lies to the left of its finite edge (a, b)
    CHECK(is_infinite(f, tr));
    const int j = index(f, typename T::vertex_descriptor(0), tr.tds());
    const auto a = bare(point(vertex(f, ccw(j), tr), tr)), b = bare(point(vertex(f, cw(j), tr), tr));
    CHECK(CGAL::orientation(a, b, q) == CGAL::LEFT_TURN);
    break;
  }
  default:
    CHECK(false);
  }
}

// Queries next to the triangulation: random points, points on its edges
// (as close as double allows), next to its vertices, and outside its hull.
template <class T, class Make>
std::vector<typename T::Point> queries(const T& tr, std::mt19937& rng, Make make)
{
  std::uniform_real_distribution<double> u(-0.2, 1.2), t(0, 1), eps(-1e-15, 1e-15);
  std::vector<typename T::Point> res;
  for(int i = 0; i < 300; ++i) res.push_back(make(u(rng), u(rng)));
  for(auto e : edges(tr)) {
    const auto a = point(source(e, tr), tr), b = point(target(e, tr), tr);
    const double ax = CGAL::to_double(a.x()), ay = CGAL::to_double(a.y());
    const double bx = CGAL::to_double(b.x()), by = CGAL::to_double(b.y());
    const double s = t(rng);
    res.push_back(make(ax + s * (bx - ax), ay + s * (by - ay)));
    res.push_back(make(ax + s * (bx - ax) + eps(rng), ay + s * (by - ay) + eps(rng)));
    res.push_back(make(ax + 2 * (bx - ax), ay + 2 * (by - ay)));   // beyond b, on the line
    if(res.size() > 3000) break;
  }
  for(auto v : vertices(tr)) {
    const auto a = point(v, tr);
    res.push_back(a);
    res.push_back(make(CGAL::to_double(a.x()) + eps(rng), CGAL::to_double(a.y()) + eps(rng)));
    if(res.size() > 4000) break;
  }
  return res;
}

template <class T, class Make>
void run(std::mt19937& rng, Make make, int n)
{
  std::uniform_real_distribution<double> u(0, 1);
  T tr;
  for(int i = 0; i < n; ++i) insert(make(u(rng), u(rng)), tr);
  // nearly collinear points along the diagonal
  for(int i = 0; i < 50; ++i) { const double s = u(rng); insert(make(s, s * (1 + 1e-14 * u(rng))), tr); }
  CHECK(is_valid(tr, true));
  std::vector<typename T::face_descriptor> starts;
  for(auto f : faces(tr.tds())) starts.push_back(f);
  for(const auto& p : queries(tr, rng, make)) {
    check_locate(tr, p, locate(p, tr));
    check_locate(tr, p, locate(p, tr, starts[rng() % starts.size()]));
  }
}

// Points on or just inside a convex hull edge for which the orientation in
// double says "outside": the inexact walk steps into the infinite face, and
// locate() must still find them inside.
template <class T>
std::size_t check_hull_guesses(const T& tr, std::mt19937& rng)
{
  using P = typename T::Point;
  std::uniform_real_distribution<double> t(0, 1);
  std::size_t wrong_guesses = 0;
  for(auto h : halfedges(tr)) {
    if(!CGAL::is_border(h, tr)) continue;
    const auto o = opposite(h, tr);                  // in the finite face
    const P a = point(source(o, tr), tr), b = point(target(o, tr), tr);
    for(int k = 0; k < 200; ++k) {
      const double s = t(rng);
      const P q(CGAL::to_double(a.x()) + s * (CGAL::to_double(b.x()) - CGAL::to_double(a.x())),
                CGAL::to_double(a.y()) + s * (CGAL::to_double(b.y()) - CGAL::to_double(a.y())));
      const double det = (b.x() - a.x()) * (q.y() - a.y()) - (b.y() - a.y()) * (q.x() - a.x());
      if(!(det < 0) || CGAL::orientation(a, b, q) == CGAL::RIGHT_TURN) continue;
      ++wrong_guesses;                               // inside or on the hull, guessed outside
      const auto lr = locate(q, tr, o.face());
      CHECK(lr.type != CGAL::Locate_type::OUTSIDE_CONVEX_HULL);
      check_locate(tr, q, lr);
    }
  }
  return wrong_guesses;
}

int main()
{
  std::mt19937 rng(17);

  using Epick = CGAL::Exact_predicates_inexact_constructions_kernel;
  using Epeck = CGAL::Exact_predicates_exact_constructions_kernel;
  static_assert(CGAL::Triangulation_structural_filtering_traits<Epick>::Use_structural_filtering_tag::value);
  static_assert(CGAL::Triangulation_structural_filtering_traits<Epeck>::Use_structural_filtering_tag::value);

  for(int t = 0; t < 5; ++t)
    run<CGAL::Indexed_Delaunay_triangulation_2<Epick>>(rng, [](double x, double y) { return Epick::Point_2(x, y); }, 500);
  {
    using DT = CGAL::Indexed_Delaunay_triangulation_2<Epick>;
    std::uniform_real_distribution<double> u(0, 1);
    DT tr;
    for(int i = 0; i < 300; ++i) insert(Epick::Point_2(u(rng), u(rng)), tr);
    const std::size_t n = check_hull_guesses(tr, rng);
    std::cout << n << " points inside or on the hull guessed outside\n";
    CHECK(n > 0);
  }
  std::cout << "Delaunay, Epick ok\n";

  for(int t = 0; t < 2; ++t)
    run<CGAL::Indexed_Delaunay_triangulation_2<Epeck>>(rng, [](double x, double y) { return Epeck::Point_2(x, y); }, 200);
  std::cout << "Delaunay, Epeck ok\n";

  for(int t = 0; t < 3; ++t)
    run<CGAL::Indexed_regular_triangulation_2<Epick>>(
      rng, [&](double x, double y) { return Epick::Weighted_point_2(Epick::Point_2(x, y), 1e-3 * double(rng() % 10)); }, 400);
  std::cout << "regular, Epick ok\n";

  // periodic: no outside; the walk crosses the domain border
  {
    using PT = CGAL::Indexed_periodic_Delaunay_triangulation_2<Epick>;
    std::uniform_real_distribution<double> u(0, 1);
    PT tr;
    for(int i = 0; i < 500; ++i) insert(Epick::Point_2(u(rng), u(rng)), tr);
    CHECK(is_valid(tr, true) && is_delaunay(tr, true));
    std::vector<PT::face_descriptor> starts;
    for(auto f : faces(tr)) starts.push_back(f);
    for(int i = 0; i < 2000; ++i) {
      const Epick::Point_2 p(u(rng), u(rng));
      const auto lr = locate(p, tr, starts[rng() % starts.size()]);
      CHECK(lr.type == CGAL::Locate_type::FACE || lr.type == CGAL::Locate_type::EDGE ||
            lr.type == CGAL::Locate_type::VERTEX);
    }
    std::cout << "periodic, Epick ok\n";
  }

  std::cout << "all tests passed\n";
}
