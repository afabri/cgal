#include <CGAL/Indexed_constrained_triangulation_plus_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include "test_itr_constrained_checks.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>

// Constraints do not cross (default tag), so no point is constructed: exact
// predicates suffice.
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using CDT  = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
using CDTP = CGAL::Indexed_constrained_Delaunay_triangulation_plus_2<K>;
using Seg = test_itr::Seg<Point>;
using test_itr::check_constrained; using test_itr::strictly_inside; using test_itr::proper_crossing; using test_itr::overlap;

template <class T>
void check(const T& tr, const std::vector<Seg>& segs) { check_constrained(tr, segs, true); }

// a vertex is removable if no segment ends at it, and all the segments through
// it are collinear (then it has two collinear constrained edges)
template <class T>
bool removable(typename T::vertex_descriptor v, const T& tr, const std::vector<Seg>& segs)
{
  const Point& p = point(v, tr);
  const Seg* line = nullptr;
  for(const Seg& s : segs) {
    if(s.first == p || s.second == p) return false;
    if(strictly_inside(s, p)) {
      if(line && (!CGAL::collinear(line->first, line->second, s.first) ||
                  !CGAL::collinear(line->first, line->second, s.second))) return false;
      line = &s;
    }
  }
  return true;
}

void cdt_run(std::mt19937& rng, int range, int steps, bool each)
{
  CDT tr;
  std::vector<Seg> segs;
  for(int s = 0; s < steps; ++s) {
    const int op = int(rng() % 10);
    if(op < 4) {
      insert(Point(int(rng() % range), int(rng() % range)), tr);
    } else if(op < 7) {
      const Seg c{ Point(int(rng() % range), int(rng() % range)), Point(int(rng() % range), int(rng() % range)) };
      if(c.first == c.second) continue;
      bool bad = false;
      for(const Seg& t : segs) bad |= proper_crossing(c, t) || overlap(c, t);
      if(bad) continue;
      insert_constraint(c.first, c.second, tr);
      segs.push_back(c);
    } else if(op < 9) {
      std::vector<CDT::vertex_descriptor> cand;
      for(auto v : finite_vertices(tr)) if(removable(v, tr, segs)) cand.push_back(v);
      if(cand.empty()) continue;
      remove(cand[rng() % cand.size()], tr);
    } else {
      if(segs.empty()) continue;
      const std::size_t i = rng() % segs.size();
      // the endpoints are vertices: locate them
      const auto va = vertex(locate(segs[i].first, tr).face, locate(segs[i].first, tr).index, tr);
      const auto vb = vertex(locate(segs[i].second, tr).face, locate(segs[i].second, tr).index, tr);
      remove_constraint(va, vb, tr);
      segs.erase(segs.begin() + std::ptrdiff_t(i));
    }
    if(each) check(tr, segs);
  }
  check(tr, segs);
}

// hierarchy: polylines of the even grid (overlaps and touching allowed, no
// crossings with the default tag); removal of points which are not input points
void plus_run(std::mt19937& rng, int steps)
{
  CDTP tr;
  struct In { std::vector<Point> pts; CGAL::Constraint_id id; };
  std::vector<In> ins;
  std::set<Point> input_points;
  auto segs_of = [&]() {
    std::vector<Seg> r;
    for(auto& in : ins) for(std::size_t i = 0; i + 1 < in.pts.size(); ++i) r.push_back({ in.pts[i], in.pts[i + 1] });
    return r;
  };
  for(int s = 0; s < steps; ++s) {
    const int op = int(rng() % 10);
    if(op < 4) {
      insert(Point(int(rng() % 30), int(rng() % 30)), tr);
    } else if(op < 6) {
      In in;
      int x = int(rng() % 30), y = int(rng() % 30);
      in.pts.push_back(Point(x, y));
      for(int i = 0; i < 2; ++i) {
        const int d = 1 + int(rng() % 8);
        if(rng() % 2) x += d; else y += d;
        in.pts.push_back(Point(x, y));
      }
      bool bad = false;
      const auto old = segs_of();
      for(std::size_t i = 0; i + 1 < in.pts.size(); ++i)
        for(const Seg& t : old) bad |= proper_crossing(Seg{ in.pts[i], in.pts[i + 1] }, t);
      if(bad) continue;
      in.id = insert_polyline_constraint(in.pts.begin(), in.pts.end(), tr);
      for(auto& p : in.pts) input_points.insert(p);
      ins.push_back(in);
    } else if(op < 9) {
      // a vertex which is no input point, with no or two collinear constrained edges
      std::vector<CDTP::vertex_descriptor> cand;
      for(auto v : finite_vertices(tr)) {
        if(input_points.count(point(v, tr))) continue;
        if(removable(v, tr, segs_of())) cand.push_back(v);
      }
      if(cand.empty()) continue;
      remove(cand[rng() % cand.size()], tr);
    } else {
      if(ins.empty()) continue;
      const std::size_t i = rng() % ins.size();
      remove_constraint(ins[i].id, tr);
      ins.erase(ins.begin() + std::ptrdiff_t(i));
      input_points.clear();
      for(auto& in : ins) for(auto& p : in.pts) input_points.insert(p);
    }
    check(tr, segs_of());
    // the vertices of each constraint follow its polyline
    for(auto& in : ins) {
      const auto vs = vertices_in_constraint(in.id, tr);
      CHECK(point(vs.front(), tr) == in.pts.front() && point(vs.back(), tr) == in.pts.back());
      for(std::size_t i = 0; i + 1 < vs.size(); ++i)
        for(auto w : finite_vertices(tr))
          if(w != vs[i] && w != vs[i + 1]) CHECK(!strictly_inside(Seg{ point(vs[i], tr), point(vs[i + 1], tr) }, point(w, tr)));
    }
  }
}

int main()
{
  std::mt19937 rng(31);
  for(int t = 0; t < 200; ++t) cdt_run(rng, (t % 2) ? 8 : 30, 80, t < 100);
  std::cout << "constrained Delaunay removal ok\n";
  for(int t = 0; t < 60; ++t) plus_run(rng, 80);
  std::cout << "hierarchy removal ok\n";
  std::cout << "all tests passed\n";
}
