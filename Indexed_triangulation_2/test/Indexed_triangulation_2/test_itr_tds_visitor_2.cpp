// Checks the documented semantics of the TDS visitor hooks: data stored per
// vertex position and per edge position must stay consistent through
// random insert_in_face / insert_in_edge / flip sequences.
#include <CGAL/Indexed_triangulation_data_structure_2.h>
#include "test_itr_utilities.h"
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>

using TDS = CGAL::Indexed_triangulation_data_structure_2;
using V = TDS::Vertex_index;
using F = TDS::Face_index;
using CGAL::ccw; using CGAL::cw;


struct Tracking_visitor : CGAL::No_tds_visitor
{
  TDS::Property_map<F, std::array<V, 3>> vtag;   // per vertex position
  TDS::Property_map<F, std::array<int, 3>> etag; // per edge position: an edge id
  const TDS* tds = nullptr;
  int next_id = 0;

  void after_insert_in_face(F f, F f1, F f2)
  {
    const auto o = vtag[f];
    const auto E = etag[f];
    const V v = tds->vertex(f, 0);
    vtag[f1] = { o[0], v, o[2] };
    vtag[f2] = { o[0], o[1], v };
    vtag[f][0] = v;
    const int e0 = next_id++, e1 = next_id++, e2 = next_id++;   // edges (v,v0), (v,v1), (v,v2)
    etag[f]  = { E[0], e2, e1 };
    etag[f1] = { e2, E[1], e0 };
    etag[f2] = { e1, e0, E[2] };
  }

  void after_insert_in_edge(F f, int i, F n, int ni, F g, F h)
  {
    const auto vf = vtag[f], vn = vtag[n];
    const auto Ef = etag[f], En = etag[n];
    const V v = tds->vertex(f, cw(i));
    vtag[f][cw(i)] = v;  vtag[n][cw(ni)] = v;
    vtag[g] = { vf[i], v, vf[cw(i)] };
    vtag[h] = { vn[ni], v, vn[cw(ni)] };
    // the documented rule gives both halves the old edge's data; ids must be
    // unique, so the second half of each side gets a fresh id shared by g and n
    const int half2 = next_id++, uv = next_id++, wv = next_id++;
    etag[f][i] = Ef[i];       etag[f][ccw(i)] = uv;     /* f[cw(i)] unchanged */
    etag[g] = { half2, Ef[ccw(i)], uv };
    etag[n][ni] = half2;      etag[n][ccw(ni)] = wv;    /* n[cw(ni)] unchanged */
    etag[h] = { En[ni], En[ccw(ni)], wv };
  }

  void after_detach_degree_3(F f, int i, F f1, int j1, F f2, int j2)
  {
    vtag[f][i] = vtag[f1][cw(j1)];
    etag[f][ccw(i)] = etag[f1][j1];
    etag[f][cw(i)] = etag[f2][j2];
  }

  void after_flip(F f, int i, F n, int ni)
  {
    const auto vf = vtag[f], vn = vtag[n];
    const auto Ef = etag[f], En = etag[n];
    vtag[f][cw(i)] = vn[ni];
    vtag[n][cw(ni)] = vf[i];
    const int e = next_id++;
    etag[f][i] = En[ccw(ni)];
    etag[f][ccw(i)] = e;
    etag[n][ni] = Ef[ccw(i)];
    etag[n][ccw(ni)] = e;
  }
};

void check(const TDS& tds, const Tracking_visitor& vis)
{
  CHECK(is_valid(tds, true));
  std::map<int, int> count;
  for(F f : faces(tds))
    for(int i = 0; i < 3; ++i) {
      CHECK(vis.vtag[f][i] == vertex(f, i, tds));
      const F n = neighbor(f, i, tds);
      CHECK(vis.etag[f][i] == vis.etag[n][mirror_index(f, i, tds)]);   // both sides agree
      ++count[vis.etag[f][i]];
    }
  for(auto [id, c] : count) CHECK(c == 2);   // each id is exactly one edge
}

int main()
{
  std::mt19937 rng(7);
  for(int trial = 0; trial < 50; ++trial) {
    TDS tds;
    Tracking_visitor vis;
    vis.vtag = tds.add_property_map<F, std::array<V, 3>>("f:vtag").first;
    vis.etag = tds.add_property_map<F, std::array<int, 3>>("f:etag").first;
    vis.tds = &tds;

    create_tetrahedron(tds);
    for(F f : faces(tds)) {
      for(int i = 0; i < 3; ++i) vis.vtag[f][i] = vertex(f, i, tds);
      for(int i = 0; i < 3; ++i) {
        const F n = neighbor(f, i, tds);
        if(f < n) { vis.etag[f][i] = vis.etag[n][mirror_index(f, i, tds)] = vis.next_id++; }
      }
    }
    check(tds, vis);

    for(int step = 0; step < 300; ++step) {
      std::vector<F> fs(faces(tds).begin(), faces(tds).end());
      const F f = fs[rng() % fs.size()];
      const int i = int(rng() % 3);
      switch(rng() % 4) {
      case 3: {
        // remove a vertex of degree 3, if any (keep at least the tetrahedron)
        if(tds.number_of_vertices() <= 4) break;
        for(V x : vertices(tds))
          if(degree(x, tds) == 3) {
            // its removal must keep a simplicial complex: the merged face's vertices are distinct
            remove_degree_3(x, tds, vis);
            break;
          }
        break;
      }
      case 0: insert_in_face(f, tds, vis); break;
      case 1: insert_in_edge(f, i, tds, vis); break;
      default: {
        // flip only if it keeps a simplicial complex
        const V a = vertex(f, i, tds), b = mirror_vertex(f, i, tds);
        bool adjacent = false;
        for(V w : CGAL::vertices_around_target(a, tds)) adjacent |= (w == b);
        if(!adjacent && degree(vertex(f, ccw(i), tds), tds) > 3 && degree(vertex(f, cw(i), tds), tds) > 3)
          flip(f, i, tds, vis);
      }
      }
      check(tds, vis);
    }
  }
  std::cout << "visitor semantics ok\n";
}
