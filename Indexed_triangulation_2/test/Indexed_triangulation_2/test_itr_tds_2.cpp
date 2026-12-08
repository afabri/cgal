#include <CGAL/Indexed_triangulation_data_structure_2.h>
#include <unordered_set>
#include "test_itr_utilities.h"
#include <iostream>

using CGAL::ccw; using CGAL::cw;
using TDS = CGAL::Indexed_triangulation_data_structure_2;
using Traits = boost::graph_traits<TDS>;
using vertex_descriptor = Traits::vertex_descriptor;
using face_descriptor = Traits::face_descriptor;

using test_itr::sum_of_degrees;

int main() {
  TDS tds;
  face_descriptor f0 = create_tetrahedron(tds);
  CHECK(is_valid(tds, true));
  CHECK(tds.number_of_vertices() == 4 && tds.number_of_faces() == 4);

  auto [pt, created] = tds.add_property_map<vertex_descriptor, double>("v:x", 1.5);
  CHECK(created);
  auto fcol = tds.add_property_map<face_descriptor, int>("f:color", 7).first;

  vertex_descriptor v = insert_in_face(f0, tds);
  put(pt, v, 42.);
  CHECK(is_valid(tds, true));
  CHECK(degree(v, tds) == 3);
  for(int k = 0; k < 20; ++k) insert_in_face(*faces(tds).begin(), tds);
  CHECK(is_valid(tds, true));
  CHECK(sum_of_degrees(tds) == 3 * tds.number_of_faces());

  // flip all flippable edges once
  int flips = 0;
  for(face_descriptor f : faces(tds))
    for(int i = 0; i < 3; ++i) {
      vertex_descriptor a = vertex(f, i, tds), b = mirror_vertex(f, i, tds);
      bool exists = false;
      for(vertex_descriptor w : CGAL::vertices_around_target(a, tds)) if(w == b) exists = true;
      if(!exists && degree(vertex(f, cw(i), tds), tds) > 3 && degree(vertex(f, ccw(i), tds), tds) > 3) {
        flip(f, i, tds); ++flips; CHECK(is_valid(tds, true));
      }
    }
  std::cout << "flips: " << flips << "\n";

  // copy, then remove + collect garbage on the copy
  TDS copy = tds;
  CHECK(is_valid(copy));
  auto cpt = copy.property_map<vertex_descriptor, double>("v:x");
  CHECK(cpt && get(*cpt, v) == 42.);
  CHECK((!copy.property_map<vertex_descriptor, int>("v:x")));  // wrong type

  // remove a degree-3 vertex (inverse of insert_in_face) by hand
  vertex_descriptor r = insert_in_face(*faces(copy).begin(), copy);
  if(degree(r, copy) == 3) {
    std::vector<face_descriptor> fs;
    for(auto f : CGAL::faces_around_target(halfedge(r, copy), copy)) fs.push_back(f);
    face_descriptor f = fs[0];
    int i = index(f, r, copy);
    face_descriptor g = neighbor(f, ccw(i), copy), h = neighbor(f, cw(i), copy);
    // new vertex for f: the one of g not in f
    vertex_descriptor w = vertex(g, cw(index(g, r, copy)), copy);
    face_descriptor ng = neighbor(g, index(g, r, copy), copy);
    face_descriptor nh = neighbor(h, index(h, r, copy), copy);
    int ig = mirror_index(g, index(g, r, copy), copy);
    int ih = mirror_index(h, index(h, r, copy), copy);
    set_vertex(f, i, w, copy);
    // f's edges: opposite ccw(i) and cw(i) now border ng / nh
    for(int k = 0; k < 3; ++k) {
      if(k == i) continue;
      vertex_descriptor a = vertex(f, ccw(k), copy), b = vertex(f, cw(k), copy);
      if(has_vertex(ng, a, copy) && has_vertex(ng, b, copy)) set_adjacency(f, k, ng, ig, copy);
      else set_adjacency(f, k, nh, ih, copy);
    }
    for(int k = 0; k < 3; ++k) set_face(vertex(f, k, copy), f, copy);
    remove_face(g, copy); remove_face(h, copy); remove_vertex(r, copy);
    CHECK(is_valid(copy, true));
    std::size_t nv = copy.number_of_vertices(), nf = copy.number_of_faces();
    copy.collect_garbage();
    CHECK(!copy.has_garbage() && copy.number_of_vertices() == nv && copy.number_of_faces() == nf);
    CHECK(num_vertices(copy) == nv && num_faces(copy) == nf);  // no gaps after collecting the garbage
    CHECK(is_valid(copy, true));
    // recycled slots after re-insertion
    insert_in_face(*faces(copy).begin(), copy);
    CHECK(is_valid(copy, true));
    std::cout << "removal + garbage collection ok\n";
  }

  // original untouched, property maps still bound
  CHECK(is_valid(tds) && get(pt, v) == 42. && get(fcol, f0) == 7);

  // internal maps cannot be removed, user maps can
  auto vf = *tds.property_map<vertex_descriptor, face_descriptor>("v:face");
  CHECK(!tds.remove_property_map(vf));
  CHECK(tds.remove_property_map(fcol) && !fcol);

  // move keeps maps valid
  TDS moved = std::move(tds);
  CHECK(is_valid(moved) && get(pt, v) == 42.);
  CHECK(tds.number_of_vertices() == 0);

  std::unordered_set<vertex_descriptor> s(vertices(moved).begin(), vertices(moved).end());
  CHECK(s.size() == moved.number_of_vertices());
  CHECK(Traits::null_vertex() == TDS::null_vertex());
  std::cout << "V=" << moved.number_of_vertices() << " F=" << moved.number_of_faces() << "\nall tests passed\n";
}
