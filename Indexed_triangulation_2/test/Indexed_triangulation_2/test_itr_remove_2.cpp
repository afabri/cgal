#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include "test_itr_utilities.h"

#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <vector>

// Only predicates on input points: exact predicates suffice.
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using WPoint = K::Weighted_point_2;
using DT = CGAL::Indexed_Delaunay_triangulation_2<K>;
using RT = CGAL::Indexed_regular_triangulation_2<K>;

K k;

// --- Delaunay ------------------------------------------------------------------------

void check_dt(const DT& dt, const std::map<DT::vertex_descriptor, Point>& alive, CGAL::Indexed_triangulation_data_structure_2::Property_map<DT::vertex_descriptor, int> label,
              const std::vector<Point>& labels)
{
  CHECK(is_valid(dt, true));
  CHECK(is_delaunay(dt, true));
  CHECK(CGAL::number_of_finite_vertices(dt) == alive.size());
  for(auto [v, p] : alive) { CHECK(point(v, dt) == p); CHECK(labels[get(label, v)] == p); }
  // expected dimension
  int dim = -1;
  if(alive.size() == 1) dim = 0;
  if(alive.size() >= 2) {
    dim = 1;
    const Point& a = alive.begin()->second; const Point& b = std::next(alive.begin())->second;
    for(auto& [v, p] : alive) if(k.orientation_2_object()(a, b, p) != CGAL::COLLINEAR) dim = 2;
  }
  CHECK(dimension(dt) == dim);
  if(dim == 2)
    for(auto f : finite_faces(dt))
      for(auto& [v, p] : alive)
        CHECK(k.side_of_oriented_circle_2_object()(point(f, 0, dt), point(f, 1, dt), point(f, 2, dt), p) != CGAL::ON_POSITIVE_SIDE);
}

void delaunay_run(std::mt19937& rng, int range, int steps, bool each)
{
  DT dt;
  auto label = dt.tds().add_property_map<DT::vertex_descriptor, int>("v:label", -1).first;
  std::vector<Point> labels;
  std::map<DT::vertex_descriptor, Point> alive;
  for(int s = 0; s < steps; ++s) {
    if(alive.empty() || rng() % 5 < 3) {
      const Point p(int(rng() % range), int(rng() % range));
      const auto v = insert(p, dt);
      if(alive.count(v) == 0) { put(label, v, int(labels.size())); labels.push_back(p); alive[v] = p; }
    } else {
      auto it = alive.begin();
      std::advance(it, rng() % alive.size());
      remove(it->first, dt);
      alive.erase(it);
    }
    if(each) check_dt(dt, alive, label, labels);
  }
  // remove everything, down to the empty triangulation
  while(!alive.empty()) {
    auto it = alive.begin();
    std::advance(it, rng() % alive.size());
    remove(it->first, dt);
    alive.erase(it);
    if(each) check_dt(dt, alive, label, labels);
  }
  CHECK(dimension(dt) == -1 && is_valid(dt, true));
}

// --- regular -------------------------------------------------------------------------

void check_rt(const RT& rt, const std::map<RT::vertex_descriptor, WPoint>& alive)
{
  CHECK(is_valid(rt, true));
  CHECK(is_regular(rt, true));
  std::size_t hidden = 0;
  for(auto v : hidden_vertices(rt)) { CHECK(alive.count(v) == 1); ++hidden; }
  CHECK(CGAL::number_of_finite_vertices(rt) + hidden == alive.size());
  for(auto [v, p] : alive) CHECK(point(v, rt).point() == p.point() && point(v, rt).weight() == p.weight());
  const auto power = k.power_side_of_oriented_power_circle_2_object();
  const auto bounded = k.power_side_of_bounded_power_circle_2_object();
  if(dimension(rt) == 2)
    for(auto f : finite_faces(rt))
      for(auto& [v, q] : alive)
        CHECK(power(point(f, 0, rt), point(f, 1, rt), point(f, 2, rt), q) != CGAL::ON_POSITIVE_SIDE);
  if(dimension(rt) == 1)
    for(auto f : finite_faces(rt)) {
      const WPoint& a = point(vertex(f, 0, rt), rt); const WPoint& b = point(vertex(f, 1, rt), rt);
      for(auto& [v, q] : alive) {
        if(test_itr::on_segment(a.point(), b.point(), q.point()))
          CHECK(bounded(a, b, q) != CGAL::ON_BOUNDED_SIDE);
      }
    }
}

void regular_run(std::mt19937& rng, int range, int wmax, int steps, bool each)
{
  RT rt;
  std::map<RT::vertex_descriptor, WPoint> alive;
  for(int s = 0; s < steps; ++s) {
    if(alive.empty() || rng() % 5 < 3) {
      const WPoint p(Point(int(rng() % range), int(rng() % range)), int(rng() % wmax));
      alive[insert(p, rt)] = p;
    } else {
      auto it = alive.begin();
      std::advance(it, rng() % alive.size());    // visible or hidden
      remove(it->first, rt);
      alive.erase(it);
    }
    if(each) check_rt(rt, alive);
  }
  while(!alive.empty()) {
    auto it = alive.begin();
    std::advance(it, rng() % alive.size());
    remove(it->first, rt);
    alive.erase(it);
    if(each) check_rt(rt, alive);
  }
  CHECK(dimension(rt) == -1 && is_valid(rt, true));
}

int main()
{
  std::mt19937 rng(23);
  for(int t = 0; t < 300; ++t) delaunay_run(rng, (t % 3 == 0) ? 4 : (t % 3 == 1 ? 9 : 200), 60, t < 150);
  { std::mt19937 r2(1); delaunay_run(r2, 100000, 4000, false); }
  std::cout << "Delaunay removal ok\n";
  for(int t = 0; t < 300; ++t) regular_run(rng, (t % 2) ? 5 : 30, (t % 3 == 0) ? 1 : (t % 3 == 1 ? 20 : 300), 60, t < 150);
  { std::mt19937 r2(2); regular_run(r2, 3000, 30000, 4000, false); }
  std::cout << "regular removal ok\n";
  std::cout << "all tests passed\n";
}
