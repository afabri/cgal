// With cocircular points, the Delaunay triangulation is made unique by the
// symbolic perturbation of Triangulation_2: the same triangulation whatever
// the order of insertion, after removals, and the same as Triangulation_2's.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>
#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Regular_triangulation_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include "test_itr_utilities.h"

#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <set>
#include <vector>

// Integer and dyadic coordinates: exact predicates and translations suffice.
using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using WPoint = K::Weighted_point_2;
using Face  = std::array<Point, 3>;   // the points of a finite face, sorted

template <class Tr>
std::set<Face> finite_faces_of(const Tr& tr)
{
  std::set<Face> res;
  for(auto f : faces(tr)) {
    Face t{ point(vertex(f, 0, tr), tr), point(vertex(f, 1, tr), tr), point(vertex(f, 2, tr), tr) };
    std::sort(t.begin(), t.end());
    res.insert(t);
  }
  return res;
}

template <class T2>
std::set<Face> finite_faces_of_t2(const T2& t2)
{
  std::set<Face> res;
  for(auto f : t2.finite_face_handles()) {
    Face t{ f->vertex(0)->point(), f->vertex(1)->point(), f->vertex(2)->point() };
    std::sort(t.begin(), t.end());
    res.insert(t);
  }
  return res;
}

// an n x n grid, with the squares of the grid cocircular, and a few circles
// through many grid points
std::vector<Point> grid(int n)
{
  std::vector<Point> pts;
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < n; ++j) pts.push_back(Point(i, j));
  // the 12 points at distance 5 from (100, 100), on a circle with no other point
  for(auto [x, y] : { std::pair{ 3, 4 }, { 4, 3 }, { 5, 0 }, { 0, 5 } })
    for(int sx : { -1, 1 })
      for(int sy : { -1, 1 })
        if((x != 0 || sx == 1) && (y != 0 || sy == 1)) pts.push_back(Point(100 + sx * x, 100 + sy * y));
  return pts;
}

int main()
{
  std::mt19937 rng(7);

  // Delaunay: insertion orders, range insertion, removals, Triangulation_2
  {
    using DT = CGAL::Indexed_Delaunay_triangulation_2<K>;
    const std::vector<Point> pts = grid(20);

    DT ref;
    for(const Point& p : pts) insert(p, ref);
    CHECK(is_valid(ref, true) && is_delaunay(ref, true));
    const std::set<Face> faces = finite_faces_of(ref);

    for(int r = 0; r < 5; ++r) {
      std::vector<Point> q = pts;
      std::shuffle(q.begin(), q.end(), rng);
      DT dt;
      for(const Point& p : q) insert(p, dt);
      CHECK(finite_faces_of(dt) == faces);
      DT range;
      insert(q.begin(), q.end(), range);
      CHECK(finite_faces_of(range) == faces);
    }

    CGAL::Delaunay_triangulation_2<K> t2(pts.begin(), pts.end());
    CHECK(finite_faces_of_t2(t2) == faces);

    // removals: the triangulation of the remaining points
    std::vector<Point> q = pts;
    std::shuffle(q.begin(), q.end(), rng);
    const std::vector<Point> removed(q.begin(), q.begin() + q.size() / 3), kept(q.begin() + q.size() / 3, q.end());
    DT dt = ref;
    for(const Point& p : removed) {
      const auto lr = locate(p, dt);
      CHECK(lr.type == CGAL::Locate_type::VERTEX);
      remove(vertex(lr.face, lr.index, dt), dt);
    }
    CHECK(is_valid(dt, true) && is_delaunay(dt, true));
    DT direct;
    insert(kept.begin(), kept.end(), direct);
    CHECK(finite_faces_of(dt) == finite_faces_of(direct));
    std::cout << "Delaunay: " << faces.size() << " faces, the same in every order, after removals, and in Triangulation_2\n";
  }

  // Constrained Delaunay: constraints through grid points, then the points in any order
  {
    using CDT = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
    const std::vector<Point> pts = grid(16);
    const std::vector<std::pair<Point, Point>> cs = { { Point(0, 0), Point(15, 15) }, { Point(0, 15), Point(6, 9) },
                                                      { Point(2, 1), Point(14, 1) } };
    std::set<Face> faces;
    for(int r = 0; r < 5; ++r) {
      std::vector<Point> q = pts;
      std::shuffle(q.begin(), q.end(), rng);
      CDT cdt;
      for(const auto& [a, b] : cs) insert_constraint(a, b, cdt);
      for(const Point& p : q) insert(p, cdt);
      CHECK(is_valid(cdt, true) && is_delaunay(cdt, true));
      if(r == 0) faces = finite_faces_of(cdt);
      else CHECK(finite_faces_of(cdt) == faces);
    }
    CGAL::Constrained_Delaunay_triangulation_2<K> t2;
    for(const auto& [a, b] : cs) t2.insert_constraint(a, b);
    t2.insert(pts.begin(), pts.end());
    CHECK(finite_faces_of_t2(t2) == faces);
    std::cout << "constrained Delaunay: " << faces.size() << " faces, the same in every order, and in Triangulation_2\n";
  }

  // Periodic: a dyadic grid on the torus
  {
    using PT = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;
    std::vector<Point> pts;
    for(int i = 0; i < 16; ++i)
      for(int j = 0; j < 16; ++j) pts.push_back(Point(i / 16., j / 16.));
    std::set<Face> faces;
    for(int r = 0; r < 5; ++r) {
      std::vector<Point> q = pts;
      std::shuffle(q.begin(), q.end(), rng);
      PT pt;
      for(const Point& p : q) insert(p, pt);
      CHECK(is_valid(pt, true) && is_delaunay(pt, true));
      if(r == 0) faces = finite_faces_of(pt);
      else CHECK(finite_faces_of(pt) == faces);
    }
    std::cout << "periodic: " << faces.size() << " faces, the same in every order\n";
  }

  // Regular: weights on a grid with ties in the power tests; the hidden points too
  {
    using RT = CGAL::Indexed_regular_triangulation_2<K>;
    std::vector<WPoint> pts;
    for(int i = 0; i < 16; ++i)
      for(int j = 0; j < 16; ++j) pts.push_back(WPoint(Point(i, j), (i * 7 + j * 3) % 3));   // weights 0, 1, 2
    auto hidden_of = [](const RT& rt) {
      std::set<Point> res;
      for(auto v : hidden_vertices(rt)) res.insert(point(v, rt).point());
      return res;
    };
    auto faces_of = [](const RT& rt) {
      std::set<Face> res;
      for(auto f : faces(rt)) {
        Face t{ point(vertex(f, 0, rt), rt).point(), point(vertex(f, 1, rt), rt).point(), point(vertex(f, 2, rt), rt).point() };
        std::sort(t.begin(), t.end());
        res.insert(t);
      }
      return res;
    };
    RT ref;
    for(const WPoint& p : pts) insert(p, ref);
    CHECK(is_valid(ref, true) && is_regular(ref, true));
    const std::set<Face> faces = faces_of(ref);
    const std::set<Point> hidden = hidden_of(ref);
    for(int r = 0; r < 5; ++r) {
      std::vector<WPoint> q = pts;
      std::shuffle(q.begin(), q.end(), rng);
      RT rt;
      for(const WPoint& p : q) insert(p, rt);
      CHECK(faces_of(rt) == faces && hidden_of(rt) == hidden);
    }
    CGAL::Regular_triangulation_2<K> t2(pts.begin(), pts.end());
    std::set<Face> t2faces;
    for(auto f : t2.finite_face_handles()) {
      Face t{ f->vertex(0)->point().point(), f->vertex(1)->point().point(), f->vertex(2)->point().point() };
      std::sort(t.begin(), t.end());
      t2faces.insert(t);
    }
    CHECK(t2faces == faces);
    CHECK(t2.number_of_hidden_vertices() == hidden.size());

    // removals: the triangulation of the remaining points
    std::vector<WPoint> q = pts;
    std::shuffle(q.begin(), q.end(), rng);
    const std::vector<WPoint> kept(q.begin() + q.size() / 3, q.end());
    RT rt = ref;
    for(auto it = q.begin(); it != q.begin() + q.size() / 3; ++it) {
      for(auto v : vertices(rt.tds()))
        if(!CGAL::is_infinite(v, rt) && point(v, rt) == *it) { remove(v, rt); break; }
    }
    CHECK(is_valid(rt, true) && is_regular(rt, true));
    RT direct;
    insert(kept.begin(), kept.end(), direct);
    CHECK(faces_of(rt) == faces_of(direct) && hidden_of(rt) == hidden_of(direct));
    std::cout << "regular: " << faces.size() << " faces, " << hidden.size()
              << " hidden points, the same in every order, after removals, and in Triangulation_2\n";
  }

  std::cout << "all tests passed\n";
}
