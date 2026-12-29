// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_TRIANGULATION_DATA_STRUCTURE_2_H
#define CGAL_INDEXED_TRIANGULATION_DATA_STRUCTURE_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/assertions.h>
#include <CGAL/Property_container.h>
#include <CGAL/Iterator_range.h>
#include <CGAL/boost/graph/iterator.h>
#include <CGAL/boost/graph/properties.h>
#include <boost/graph/graph_traits.hpp>
#include <boost/iterator/iterator_facade.hpp>
#include <boost/property_map/property_map.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <tuple>
#include <algorithm>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

namespace CGAL {

class Indexed_triangulation_data_structure_2;

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {

// ---------------------------------------------------------------------------
// Indices
// ---------------------------------------------------------------------------

template <class Derived>
class Index
{
public:
  using size_type = std::uint32_t;

  Index() : idx_((std::numeric_limits<size_type>::max)()) {}
  explicit Index(size_type i) : idx_(i) {}

  size_type idx() const { return idx_; }
  operator size_type() const { return idx_; }

  bool is_valid() const { return idx_ != (std::numeric_limits<size_type>::max)(); }
  void reset() { idx_ = (std::numeric_limits<size_type>::max)(); }

  Derived& operator++() { ++idx_; return static_cast<Derived&>(*this); }
  Derived& operator--() { --idx_; return static_cast<Derived&>(*this); }
  Derived operator++(int) { Derived tmp(idx_); ++idx_; return tmp; }
  Derived operator--(int) { Derived tmp(idx_); --idx_; return tmp; }

  friend bool operator==(const Derived& a, const Derived& b) { return a.idx_ == b.idx_; }
  friend bool operator!=(const Derived& a, const Derived& b) { return a.idx_ != b.idx_; }
  friend bool operator< (const Derived& a, const Derived& b) { return a.idx_ <  b.idx_; }

  friend std::size_t hash_value(const Derived& i) { return i.idx_; }

private:
  size_type idx_;
};

class Vertex_index : public Index<Vertex_index>
{
public:
  using Index<Vertex_index>::Index;
  friend std::ostream& operator<<(std::ostream& os, const Vertex_index& v)
  { return v.is_valid() ? (os << 'v' << v.idx()) : (os << "v-null"); }
};

class Face_index : public Index<Face_index>
{
public:
  using Index<Face_index>::Index;
  friend std::ostream& operator<<(std::ostream& os, const Face_index& f)
  { return f.is_valid() ? (os << 'f' << f.idx()) : (os << "f-null"); }
};

// The slot `i` of a face stores the opposite of its edge `i`: the neighbor
// `g` and, in dimension 2, the index `j` with `neighbor(g, j) == f`, encoded
// as `4 * g + j`. The neighbor is decoded by an arithmetic shift, which keeps
// the null code (all bits set) null. In dimension 1 the index bits are not
// maintained.
struct Opposite
{
  std::uint32_t code = ~std::uint32_t(0);
};

// The halfedge of face `f` opposite to its vertex `i`, encoded as `3 * f + i`.
// It goes from `vertex(f, ccw(i))` to `vertex(f, cw(i))`.
class Halfedge_index : public Index<Halfedge_index>
{
public:
  using Index<Halfedge_index>::Index;

  Halfedge_index(Face_index f, int i)
    : Index<Halfedge_index>(f.is_valid() ? size_type(3 * f.idx() + size_type(i))
                                         : (std::numeric_limits<size_type>::max)())
  { CGAL_precondition(0 <= i && i < 3); }

  // The face of the data structure containing the halfedge. In a
  // triangulation it may be an infinite face, for which `face(h, tr)`
  // returns the null face.
  Face_index face() const { return is_valid() ? Face_index(idx() / 3) : Face_index(); }
  // The index, in `face()`, of the vertex opposite to the halfedge.
  int index() const { return int(idx() % 3); }

  friend std::ostream& operator<<(std::ostream& os, const Halfedge_index& h)
  { return h.is_valid() ? (os << 'h' << h.face().idx() << ':' << h.index()) : (os << "h-null"); }
};

// An edge: one of its halfedges, and the smaller of its two halfedge indices,
// which identifies the edge. Two edge indices are equal if they are the same
// edge, whatever halfedge they hold. `halfedge()` returns the halfedge the
// edge was made from, so that `source()` and `target()` of an out-edge are
// the expected vertices.
class Edge_index
{
public:
  using size_type = std::uint32_t;

  Edge_index() = default;
  Edge_index(Halfedge_index h, Halfedge_index key) : h_(h), key_(key) {}

  Halfedge_index halfedge() const { return h_; }
  // The smaller of the two halfedge indices; not dense.
  size_type idx() const { return key_.idx(); }
  bool is_valid() const { return h_.is_valid(); }

  friend bool operator==(const Edge_index& a, const Edge_index& b) { return a.key_ == b.key_; }
  friend bool operator!=(const Edge_index& a, const Edge_index& b) { return a.key_ != b.key_; }
  friend bool operator< (const Edge_index& a, const Edge_index& b) { return a.key_ <  b.key_; }
  friend std::size_t hash_value(const Edge_index& e) { return e.key_.idx(); }

  friend std::ostream& operator<<(std::ostream& os, const Edge_index& e)
  { return e.is_valid() ? (os << 'e' << e.key_.face().idx() << ':' << e.key_.index()) : (os << "e-null"); }

private:
  Halfedge_index h_, key_;
};

} // namespace ITDS_2_internal
/// \endcond

// ---------------------------------------------------------------------------
// The data structure
// ---------------------------------------------------------------------------

/*!
\ingroup PkgIndexedTriangulation2TDS

An index-based triangulation data structure, in the spirit of
`Surface_mesh`: vertices and faces are plain indices, and everything stored
per element, the connectivity included, lives in a property array of a
property container. The class has a minimal set of member functions; the
navigation and modification API is a set of free functions, like the BGL API
of `Surface_mesh`. The data structure is a model of the graph concepts of the
\ref PkgBGL "CGAL BGL package" (`FaceListGraph`, `HalfedgeListGraph`,
`EdgeListGraph`, `VertexListGraph`, `IncidenceGraph`, `AdjacencyGraph`): in
dimension 2 it is a closed surface, the infinite vertex and the infinite faces
included.

The conventions are the ones of `Triangulation_data_structure_2`:
- the vertices of a face are indexed 0, 1, 2 in counterclockwise order;
- `neighbor(f, i)` is the face opposite to `vertex(f, i)`;
- the dimension is -2 for an empty data structure, then -1, 0, 1 or 2;
- in dimension 1 a face is an edge, with vertices 0 and 1, and neighbors 0 and 1;
- in dimension 2 the data structure is a closed surface: a sphere for
  triangulations of the plane (completed by an infinite vertex), a torus
  for periodic triangulations.

The combinatorial operations assume a simplicial complex (the three vertices
of a face are distinct, two faces share at most one edge); the geometric layer
guarantees it.

The internal property maps are `"v:face"`, `"v:removed"`, `"f:vertices"`,
`"f:opposites"` and `"f:removed"`; they cannot be removed. `"f:opposites"`
stores, for each edge of a face, the neighbor and the index of the edge in it,
in 32 bits: the number of faces is less than \f$ 2^{29} \f$.

\cgalModels{IndexedTriangulationDataStructure_2}
*/
class Indexed_triangulation_data_structure_2
{
  using Self = Indexed_triangulation_data_structure_2;

public:
  /// \name Types
  /// @{

  /// Size type, used for indices.
  using size_type    = std::uint32_t;
  /// The vertex index. Default constructed, it is the null vertex.
  using Vertex_index = ITDS_2_internal::Vertex_index;
  /// The face index. Default constructed, it is the null face.
  using Face_index   = ITDS_2_internal::Face_index;
private:
  using Opposite     = ITDS_2_internal::Opposite;
public:
  /// The halfedge index: the halfedge of face `f` opposite to its vertex `i`,
  /// constructed as `Halfedge_index(f, i)` and encoded as `3 * f + i`. It
  /// goes from `vertex(f, ccw(i))` to `vertex(f, cw(i))`. `h.face()` and
  /// `h.index()` return `f` and `i`. Default constructed, it is the null halfedge.
  using Halfedge_index = ITDS_2_internal::Halfedge_index;
  /// The edge index. It holds one of the two halfedges of the edge,
  /// `e.halfedge()`, and compares equal to the edge index made from the other
  /// one. Edge indices are obtained with \link PkgIndexedTriangulation2TDSGraph `edge(h, tds)`\endlink.
  using Edge_index     = ITDS_2_internal::Edge_index;

  /// The property map of the property of value type `T` attached to the
  /// elements of index type `I` (`Vertex_index` or `Face_index`). It is a
  /// model of `LvaluePropertyMap` (of `ReadWritePropertyMap` for `bool`).
  /// It stays valid as long as the property is not removed and the data
  /// structure is not destroyed; moving or swapping the data structure keeps
  /// it valid.
  template <class I, class T>
  using Property_map = Property_array_handle<I, T>;

  /// Iterator over the indices of the elements which are not removed, in
  /// increasing order. Its value type and reference type are `I`.
  template <class I>
  class Index_iterator
    : public boost::iterator_facade<Index_iterator<I>, I,
                                    boost::bidirectional_traversal_tag, I>
  {
  public:
    Index_iterator() = default;
    Index_iterator(I i, const Self* tds) : i_(i), tds_(tds) { skip_forward(); }

  private:
    friend class boost::iterator_core_access;

    I dereference() const { return i_; }
    bool equal(const Index_iterator& o) const { return i_ == o.i_; }
    void increment() { ++i_; skip_forward(); }
    // Precondition: *this is not the first iterator of the full range. For a
    // subrange (e.g. the finite vertices of a triangulation), stepping before
    // its begin is a contract violation, but lands on a valid element.
    void decrement()
    {
      do {
        CGAL_precondition(size_type(i_) != 0);   // would wrap around
        --i_;
      } while(tds_->is_removed(i_));
    }

    void skip_forward()
    {
      const size_type n = tds_->template capacity<I>();
      while(size_type(i_) < n && tds_->is_removed(i_)) ++i_;
    }

    I i_;
    const Self* tds_ = nullptr;
  };

  /// Iterator over the vertices.
  using Vertex_iterator = Index_iterator<Vertex_index>;
  /// Iterator over the faces.
  using Face_iterator   = Index_iterator<Face_index>;
  /// Range of vertices.
  using Vertex_range    = Iterator_range<Vertex_iterator>;
  /// Range of faces.
  using Face_range      = Iterator_range<Face_iterator>;
  /// @}

  /// \name Creation
  /// @{

  /// An empty data structure, of dimension -2.
  Indexed_triangulation_data_structure_2() { init_internal_maps(); }

  /// Copy constructor. All properties are copied; property maps obtained
  /// from `o` refer to `o`.
  Indexed_triangulation_data_structure_2(const Self& o)
    : vprops_(o.vprops_), fprops_(o.fprops_), dimension_(o.dimension_)
  { init_internal_maps(); }

  /// Move constructor. Property maps obtained from `o` refer to `*this`.
  Indexed_triangulation_data_structure_2(Self&& o) noexcept
    : Indexed_triangulation_data_structure_2()
  { swap(o); }

  /// Assignment.
  Self& operator=(Self o) noexcept { swap(o); return *this; }

  /// Swaps two data structures. Property maps follow their data structure.
  void swap(Self& o) noexcept
  {
    using std::swap;
    vprops_.swap(o.vprops_);
    fprops_.swap(o.fprops_);
    swap(vface_, o.vface_);
    swap(fvertices_, o.fvertices_);
    swap(fopposites_, o.fopposites_);
    swap(dimension_, o.dimension_);
    swap(cached_vertex_property_, o.cached_vertex_property_);
    swap(cached_vertex_data_, o.cached_vertex_data_);
    update_cache();
    o.update_cache();
  }

  /// \cond SKIP_IN_MANUAL
  friend void swap(Self& a, Self& b) noexcept { a.swap(b); }
  /// \endcond
  /// @}

  /// \name Dimension
  /// @{

  /// The dimension, from -2 (empty) to 2.
  int dimension() const { return dimension_; }
  /// Sets the dimension. Low level: nothing else is changed.
  void set_dimension(int d) { CGAL_precondition(-2 <= d && d <= 2); dimension_ = d; }
  /// @}

  /// \name Elements
  /// Creation and removal of elements are low level: incidences are not updated.
  /// A removed slot is reused by the next creation, with default property values.
  /// @{

  /// Adds a vertex without incident face (an isolated vertex).
  Vertex_index add_vertex()
  {
    const Vertex_index v = vprops_.emplace();
    if(vprops_.capacity() != cache_.vcapacity) update_cache();
    return v;
  }

  /// Adds the face `(v0, v1, v2)`, with null neighbors.
  Face_index add_face(Vertex_index v0 = Vertex_index(),
                      Vertex_index v1 = Vertex_index(),
                      Vertex_index v2 = Vertex_index())
  {
    CGAL_precondition(fprops_.num_indices() < (size_type(1) << 29));   // the encoding of Opposite
    const Face_index f = fprops_.emplace();
    if(fprops_.capacity() != cache_.fcapacity) update_cache();
    cache_.fvertices[f] = { v0, v1, v2 };
    return f;
  }

  /// Marks `v` as removed.
  void remove_vertex(Vertex_index v)
  {
    CGAL_precondition(has_valid_index(v) && !is_removed(v));
    vprops_.erase(v);
  }

  /// Marks `f` as removed.
  void remove_face(Face_index f)
  {
    CGAL_precondition(has_valid_index(f) && !is_removed(f));
    fprops_.erase(f);
  }

  /// Whether `v` is removed.
  bool is_removed(Vertex_index v) const { return vprops_.is_removed(v); }
  /// Whether `f` is removed.
  bool is_removed(Face_index f) const { return fprops_.is_removed(f); }

  /// Whether `v` is the index of a slot, removed or not.
  bool has_valid_index(Vertex_index v) const { return v.is_valid() && std::size_t(v) < vprops_.num_indices(); }
  /// Whether `f` is the index of a slot, removed or not.
  bool has_valid_index(Face_index f) const { return f.is_valid() && std::size_t(f) < fprops_.num_indices(); }
  /// @}

  /// \name Sizes and Garbage
  /// @{

  /// The number of vertices which are not removed (isolated ones included).
  size_type number_of_vertices() const { return size_type(vprops_.size()); }
  /// The number of faces which are not removed.
  size_type number_of_faces() const { return size_type(fprops_.size()); }
  /// The number of removed vertices.
  size_type number_of_removed_vertices() const { return size_type(vprops_.number_of_removed_elements()); }
  /// The number of removed faces.
  size_type number_of_removed_faces() const { return size_type(fprops_.number_of_removed_elements()); }

  /// The number of slots of elements of index type `I`, removed ones included.
  template <class I> size_type capacity() const;

  /// Whether there are removed elements.
  bool has_garbage() const { return vprops_.has_garbage() || fprops_.has_garbage(); }

  /// Compacts the arrays, keeping the relative order of the elements: an
  /// element which is never removed and has index 0 keeps index 0 (this is
  /// what `Plane_space` relies on for its infinite vertex). The indices of
  /// the other elements may change; property maps stay valid, the internal
  /// properties are updated, but the values of the other properties which are
  /// indices are not. For the data structure of a triangulation, call
  /// \link PkgIndexedTriangulation2Storage `collect_garbage(tr)`\endlink instead, which also updates the indices
  /// held by the variant.
  void collect_garbage()
  {
    if(!has_garbage()) return;
    reorder(std::vector<Vertex_index>(vertices().begin(), vertices().end()),
            std::vector<Face_index>(faces().begin(), faces().end()));
  }

  /// Renumbers the elements: `vertices[i]` gets index `i`, and `faces[i]`
  /// index `i`, with all their properties. Every element which is not removed
  /// appears once in `vertices` or `faces`; the removed elements are
  /// discarded, as by \link CGAL::Indexed_triangulation_data_structure_2::collect_garbage() `collect_garbage()`\endlink.
  /// Property maps stay valid; the internal properties are updated, the
  /// values of the other properties which are indices are not.
  void reorder(const std::vector<Vertex_index>& vertices, const std::vector<Face_index>& faces)
  {
    CGAL_precondition(vertices.size() == number_of_vertices() && faces.size() == number_of_faces());

    // old index -> new index, null for the removed elements
    std::vector<Vertex_index> vmap(vprops_.num_indices());
    std::vector<Face_index> fmap(fprops_.num_indices());
    for(std::size_t i = 0; i < vertices.size(); ++i) {
      CGAL_precondition(has_valid_index(vertices[i]) && !is_removed(vertices[i]) && !vmap[vertices[i]].is_valid());
      vmap[vertices[i]] = Vertex_index(size_type(i));
    }
    for(std::size_t i = 0; i < faces.size(); ++i) {
      CGAL_precondition(has_valid_index(faces[i]) && !is_removed(faces[i]) && !fmap[faces[i]].is_valid());
      fmap[faces[i]] = Face_index(size_type(i));
    }

    permute(vprops_, vmap);
    permute(fprops_, fmap);

    const Vertex_index null_v;
    const Face_index null_f;
    auto new_v = [&](Vertex_index v) { return (v.is_valid() && std::size_t(v) < vmap.size()) ? vmap[v] : null_v; };
    auto new_f = [&](Face_index f) { return (f.is_valid() && std::size_t(f) < fmap.size()) ? fmap[f] : null_f; };

    for(size_type i = 0; i < size_type(vprops_.num_indices()); ++i) {
      Vertex_index v(i);
      vface_[v] = new_f(vface_[v]);
    }
    for(size_type i = 0; i < size_type(fprops_.num_indices()); ++i) {
      Face_index f(i);
      for(int j = 0; j < 3; ++j) {
        fvertices_[f][j] = new_v(fvertices_[f][j]);
        Opposite& o = fopposites_[f][j];
        const Face_index g = new_f(decode(o));
        o.code = g.is_valid() ? (size_type(g) << 2) | (o.code & 3) : ~size_type(0);
      }
    }
    update_cache();
  }

  /// Removes all elements; user property maps are kept, and emptied.
  void clear()
  {
    vprops_.clear();
    fprops_.clear();
    dimension_ = -2;
    update_cache();
  }

  /// Reserves memory for `nv` vertices and `nf` faces.
  void reserve(size_type nv, size_type nf)
  {
    vprops_.reserve(nv);
    fprops_.reserve(nf);
    update_cache();
  }

  /// Releases unused memory.
  void shrink_to_fit()
  {
    vprops_.shrink_to_fit();
    fprops_.shrink_to_fit();
    update_cache();
  }

  /// @}

  /// \name Ranges
  /// @{

  /// The vertices which are not removed.
  Vertex_range vertices() const
  {
    return { Vertex_iterator(Vertex_index(0), this),
             Vertex_iterator(Vertex_index(size_type(vprops_.num_indices())), this) };
  }

  /// The faces which are not removed.
  Face_range faces() const
  {
    return { Face_iterator(Face_index(0), this),
             Face_iterator(Face_index(size_type(fprops_.num_indices())), this) };
  }

  /// @}

  /// \name Incidences
  /// Low level access; the free functions of the same names are the API.
  /// @{

  /// A face incident to `v`, null for an isolated vertex.
  Face_index face(Vertex_index v) const { return cache_.vface[v]; }
  /// Sets the incident face of `v`.
  void set_face(Vertex_index v, Face_index f) { cache_.vface[v] = f; }

  /// The vertex `i` of `f`.
  Vertex_index vertex(Face_index f, int i) const { CGAL_precondition(0 <= i && i < 3); return cache_.fvertices[f][i]; }
  /// Sets the vertex `i` of `f`.
  void set_vertex(Face_index f, int i, Vertex_index v) { CGAL_precondition(0 <= i && i < 3); cache_.fvertices[f][i] = v; }

  /// The neighbor of `f` opposite to its vertex `i`.
  Face_index neighbor(Face_index f, int i) const { CGAL_precondition(0 <= i && i < 3); return decode(cache_.fopposites[f][i]); }

  /// In dimension 2, the index `j` with `neighbor(neighbor(f, i), j) == f`,
  /// which `mirror_index()` returns. It is stored with the neighbor.
  /// \pre `dimension() == 2`
  int opposite_index(Face_index f, int i) const
  {
    CGAL_precondition(dimension_ == 2 && 0 <= i && i < 3);
    return int(cache_.fopposites[f][i].code & 3);
  }

  /// Makes the edge `i` of `f` and the edge `j` of `g` opposite to each other:
  /// `neighbor(f, i) == g` with `opposite_index(f, i) == j`, and conversely.
  void link(Face_index f, int i, Face_index g, int j)
  {
    set_opposite(f, i, g, j);
    set_opposite(g, j, f, i);
  }

  /// Sets the edge `i` of `f` only: `neighbor(f, i) == g` and
  /// `opposite_index(f, i) == j`.
  /// \note The edge `j` of `g` is not changed: the adjacency is not valid until
  /// it is set to `(f, i)` as well. Prefer `link()`, which sets both.
  void set_opposite(Face_index f, int i, Face_index g, int j)
  {
    CGAL_precondition(0 <= i && i < 3 && 0 <= j && j < 3);
    cache_.fopposites[f][i].code = g.is_valid() ? (size_type(g) << 2) | size_type(j) : ~size_type(0);
  }

  /// Sets the neighbor of `f` opposite to its vertex `i`, without its
  /// opposite index.
  /// \note In dimension 2, `mirror_index(f, i)` is then wrong until the
  /// opposite index is set, with `set_opposite()`, `link()` or
  /// `update_opposite_indices()`. Below dimension 2 the opposite indices are
  /// not used.
  void set_neighbor(Face_index f, int i, Face_index g) { set_opposite(f, i, g, 0); }

  /// Computes the opposite indices of all faces from their neighbors, after
  /// the adjacencies have been set with `set_neighbor()`: when the dimension
  /// becomes 2.
  /// \pre `dimension() == 2`, and the neighbors are reciprocal
  void update_opposite_indices()
  {
    CGAL_precondition(dimension_ == 2);
    for(Face_index f : faces())
      for(int i = 0; i < 3; ++i) {
        const Face_index g = neighbor(f, i);
        const Vertex_index a = vertex(f, i == 2 ? 0 : i + 1);
        int k = 0;
        while(vertex(g, k) != a) ++k;
        set_opposite(f, i, g, k == 2 ? 0 : k + 1);   // ccw of the index of `a` in `g`
      }
  }
  /// @}

  /// \name Property Maps
  /// @{

  /// Adds a property of value type `T`, with default value `t`, to the
  /// elements of index type `I`. If a property of that name and value type
  /// exists, returns its map and `false`. If a property of that name and
  /// another value type exists, returns a null map and `false`.
  template <class I, class T>
  std::pair<Property_map<I, T>, bool>
  add_property_map(const std::string& name, const T& t = T())
  { return container<I>().template get_or_add_property<T>(name, t); }

  /// The property map of that name and value type, if it exists.
  template <class I, class T>
  std::optional<Property_map<I, T>> property_map(const std::string& name) const
  { return container<I>().template get_property<T>(name); }

  /// Removes a property; returns `false` for the internal ones.
  template <class I, class T>
  bool remove_property_map(Property_map<I, T>& pm)
  {
    if(is_internal(pm)) return false;
    return container<I>().remove_property(pm);
  }

  /// The names of the properties of the elements of index type `I`.
  template <class I>
  std::vector<std::string> properties() const { return container<I>().properties(); }
  /// @}

  /// \name Null Elements
  /// @{

  /// The null vertex.
  static Vertex_index null_vertex() { return Vertex_index(); }
  /// The null face.
  static Face_index null_face() { return Face_index(); }
  /// @}

private:
  template <class I> using Container = Property_container<I>;
  template <class I> Container<I>& container();
  template <class I> const Container<I>& container() const;

  // Moves the element of index i to index map[i], and drops the removed
  // elements, whose image is null. The garbage collection of the container
  // drops them, keeping the order; then the elements are permuted, with one
  // swap per displaced element, following the cycles. For `collect_garbage()`
  // the permutation is the identity, and there is no swap.
  template <class I>
  static void permute(Container<I>& c, const std::vector<I>& map)
  {
    const std::vector<std::size_t> compact = c.collect_garbage(Garbage_collection::KEEP_ORDER);
    std::vector<std::size_t> dest(c.num_indices());
    for(std::size_t i = 0; i < map.size(); ++i)
      if(map[i].is_valid())
        dest[compact[i]] = std::size_t(map[i]);
    for(std::size_t i = 0; i < dest.size(); ++i)
      while(dest[i] != i) {
        const std::size_t j = dest[i];
        c.swap(I(size_type(i)), I(size_type(j)));
        std::swap(dest[i], dest[j]);
      }
  }

  template <class I, class T>
  bool is_internal(const Property_map<I, T>& pm) const
  {
    if constexpr(std::is_same_v<I, Vertex_index>) {
      if constexpr(std::is_same_v<T, Face_index>) if(pm == vface_) return true;
    } else {
      if constexpr(std::is_same_v<T, std::array<Vertex_index, 3>>) if(pm == fvertices_) return true;
      if constexpr(std::is_same_v<T, std::array<Opposite, 3>>)     if(pm == fopposites_) return true;
    }
    return false;
  }

  // Binds the internal maps, creating the properties if needed (after a copy
  // the properties already exist in the copied containers). The removal
  // flags, "v:removed" and "f:removed", are those of the containers.
  void init_internal_maps()
  {
    vface_      = vprops_.get_or_add_property<Face_index>("v:face").first;
    fvertices_  = fprops_.get_or_add_property<std::array<Vertex_index, 3>>("f:vertices").first;
    fopposites_ = fprops_.get_or_add_property<std::array<Opposite, 3>>("f:opposites").first;
    update_cache();
  }

  // The base addresses of the internal arrays, and of one more vertex array
  // (the points of a triangulation): the accessors read them directly, which
  // saves the two indirections of a property map (handle -> array -> data).
  // They are updated by every operation that may move the arrays: a growth
  // of the capacity, reserve(), shrink_to_fit(), clear(), reorder(), swap(),
  // copy and move.
  template <class T>
  struct Array_ref
  {
    T* base = nullptr;
    T& operator[](std::size_t i) const { return base[i]; }
  };

  struct Cache
  {
    Array_ref<Face_index> vface;
    Array_ref<std::array<Vertex_index, 3>> fvertices;
    Array_ref<std::array<Opposite, 3>> fopposites;
    const void* vertex_data = nullptr;
    std::size_t vcapacity = 0, fcapacity = 0;
  };

  void update_cache()
  {
    cache_.vface.base      = vface_.array().data();
    cache_.fvertices.base  = fvertices_.array().data();
    cache_.fopposites.base = fopposites_.array().data();
    cache_.vertex_data = cached_vertex_property_ ? cached_vertex_data_(cached_vertex_property_) : nullptr;
    cache_.vcapacity = vprops_.capacity();
    cache_.fcapacity = fprops_.capacity();
  }

public:
  /// \cond SKIP_IN_MANUAL
  // Caches the base address of the vertex property `pm` too: for the points
  // of a triangulation, read by `cached_vertex_data()`.
  template <class T>
  void cache_vertex_property(const Property_map<Vertex_index, T>& pm)
  {
    cached_vertex_property_ = &pm.array();
    cached_vertex_data_ = [](const void* a) -> const void*
                          { return static_cast<const Property_array<Vertex_index, T>*>(a)->data(); };
    update_cache();
  }
  const void* cached_vertex_data() const { return cache_.vertex_data; }
  /// \endcond

private:
  Cache cache_;
  const void* cached_vertex_property_ = nullptr;
  const void* (*cached_vertex_data_)(const void*) = nullptr;

  Container<Vertex_index> vprops_{"v:removed"};
  Container<Face_index>   fprops_{"f:removed"};

  Property_map<Vertex_index, Face_index>                  vface_;
  Property_map<Face_index, std::array<Vertex_index, 3>>   fvertices_;
  Property_map<Face_index, std::array<Opposite, 3>>       fopposites_;

  static Face_index decode(Opposite o)
  { return Face_index(size_type(std::int32_t(o.code) >> 2)); }   // keeps the null code null

  int dimension_ = -2;
};

/// \cond SKIP_IN_MANUAL
template <>
inline Indexed_triangulation_data_structure_2::Container<Indexed_triangulation_data_structure_2::Vertex_index>&
Indexed_triangulation_data_structure_2::container<Indexed_triangulation_data_structure_2::Vertex_index>() { return vprops_; }
template <>
inline Indexed_triangulation_data_structure_2::Container<Indexed_triangulation_data_structure_2::Face_index>&
Indexed_triangulation_data_structure_2::container<Indexed_triangulation_data_structure_2::Face_index>() { return fprops_; }
template <>
inline const Indexed_triangulation_data_structure_2::Container<Indexed_triangulation_data_structure_2::Vertex_index>&
Indexed_triangulation_data_structure_2::container<Indexed_triangulation_data_structure_2::Vertex_index>() const { return vprops_; }
template <>
inline const Indexed_triangulation_data_structure_2::Container<Indexed_triangulation_data_structure_2::Face_index>&
Indexed_triangulation_data_structure_2::container<Indexed_triangulation_data_structure_2::Face_index>() const { return fprops_; }

template <>
inline Indexed_triangulation_data_structure_2::size_type
Indexed_triangulation_data_structure_2::capacity<Indexed_triangulation_data_structure_2::Vertex_index>() const
{ return size_type(vprops_.num_indices()); }
template <>
inline Indexed_triangulation_data_structure_2::size_type
Indexed_triangulation_data_structure_2::capacity<Indexed_triangulation_data_structure_2::Face_index>() const
{ return size_type(fprops_.num_indices()); }

/// \endcond

// ---------------------------------------------------------------------------
// Free functions
// ---------------------------------------------------------------------------

/// \cond SKIP_IN_MANUAL
using ITDS_2 = Indexed_triangulation_data_structure_2;
/// \endcond

/// \addtogroup PkgIndexedTriangulation2TDSFunctions
/// @{

// Written with `?:` rather than `% 3`, which compiles to a multiplication
// and shifts: these are on every path of insertion and location.
/// The index following `i` counterclockwise in a face: `(i + 1) % 3`.
/// \pre `0 <= i < 3`
inline constexpr int ccw(int i) { return i == 2 ? 0 : i + 1; }
/// The index following `i` clockwise in a face: `(i + 2) % 3`.
/// \pre `0 <= i < 3`
inline constexpr int cw(int i)  { return i == 0 ? 2 : i - 1; }

/// The vertices which are not removed.
inline ITDS_2::Vertex_range vertices(const ITDS_2& tds) { return tds.vertices(); }
/// The faces which are not removed.
inline ITDS_2::Face_range   faces(const ITDS_2& tds)    { return tds.faces(); }
/// An upper bound of the vertex indices, as required by the BGL: the number of
/// vertices, the removed ones included. The number of vertices is `tds.number_of_vertices()`.
inline ITDS_2::size_type num_vertices(const ITDS_2& tds) { return tds.capacity<ITDS_2::Vertex_index>(); }
/// An upper bound of the face indices, as required by the BGL: the number of
/// faces, the removed ones included. The number of faces is `tds.number_of_faces()`.
inline ITDS_2::size_type num_faces(const ITDS_2& tds)    { return tds.capacity<ITDS_2::Face_index>(); }
/// The dimension.
inline int dimension(const ITDS_2& tds) { return tds.dimension(); }

/// Adds an isolated vertex.
inline ITDS_2::Vertex_index add_vertex(ITDS_2& tds) { return tds.add_vertex(); }

/// Adds the face `(v0, v1, v2)`, with null neighbors.
inline ITDS_2::Face_index add_face(ITDS_2::Vertex_index v0, ITDS_2::Vertex_index v1,
                                   ITDS_2::Vertex_index v2, ITDS_2& tds)
{ return tds.add_face(v0, v1, v2); }

/// Marks `v` as removed (low level).
inline void remove_vertex(ITDS_2::Vertex_index v, ITDS_2& tds) { tds.remove_vertex(v); }
/// Marks `f` as removed (low level).
inline void remove_face(ITDS_2::Face_index f, ITDS_2& tds) { tds.remove_face(f); }

/// A face incident to `v`, null for an isolated vertex.
inline ITDS_2::Face_index face(ITDS_2::Vertex_index v, const ITDS_2& tds) { return tds.face(v); }
/// Sets the incident face of `v` (low level).
inline void set_face(ITDS_2::Vertex_index v, ITDS_2::Face_index f, ITDS_2& tds) { tds.set_face(v, f); }

/// The vertex `i` of `f`.
inline ITDS_2::Vertex_index vertex(ITDS_2::Face_index f, int i, const ITDS_2& tds) { return tds.vertex(f, i); }
/// Sets the vertex `i` of `f` (low level).
inline void set_vertex(ITDS_2::Face_index f, int i, ITDS_2::Vertex_index v, ITDS_2& tds) { tds.set_vertex(f, i, v); }

/// The neighbor of `f` opposite to its vertex `i`.
inline ITDS_2::Face_index neighbor(ITDS_2::Face_index f, int i, const ITDS_2& tds) { return tds.neighbor(f, i); }
/// Sets the neighbor of `f` opposite to its vertex `i` (low level).
inline void set_neighbor(ITDS_2::Face_index f, int i, ITDS_2::Face_index n, ITDS_2& tds) { tds.set_neighbor(f, i, n); }

/// Whether `v` is a vertex of `f`.
inline bool has_vertex(ITDS_2::Face_index f, ITDS_2::Vertex_index v, const ITDS_2& tds)
{
  return tds.vertex(f, 0) == v || tds.vertex(f, 1) == v || tds.vertex(f, 2) == v;
}

/// Whether `n` is a neighbor of `f`.
inline bool has_neighbor(ITDS_2::Face_index f, ITDS_2::Face_index n, const ITDS_2& tds)
{
  return tds.neighbor(f, 0) == n || tds.neighbor(f, 1) == n || tds.neighbor(f, 2) == n;
}

/// The index of `v` in `f`.
/// \pre \link PkgIndexedTriangulation2TDSFunctions `has_vertex(f, v, tds)`\endlink
inline int index(ITDS_2::Face_index f, ITDS_2::Vertex_index v, const ITDS_2& tds)
{
  if(tds.vertex(f, 0) == v) return 0;
  if(tds.vertex(f, 1) == v) return 1;
  CGAL_precondition(tds.vertex(f, 2) == v);
  return 2;
}

/// The index of the neighbor `n` of `f`.
/// \pre \link PkgIndexedTriangulation2TDSFunctions `has_neighbor(f, n, tds)`\endlink
inline int index(ITDS_2::Face_index f, ITDS_2::Face_index n, const ITDS_2& tds)
{
  if(tds.neighbor(f, 0) == n) return 0;
  if(tds.neighbor(f, 1) == n) return 1;
  CGAL_precondition(tds.neighbor(f, 2) == n);
  return 2;
}

/// The index of `f` in \link PkgIndexedTriangulation2TDSFunctions `neighbor(f, i, tds)`\endlink. It is found through a shared
/// vertex, so it is correct even when the two faces share two edges.
/// \pre `dimension(tds) >= 1`
/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {
// `mirror_index()` in dimension 2: small enough to be inlined, also in flip()
// and insert_in_face(), which call it directly. A call that is not inlined
// forces the values live across it out of the registers: a third of the
// instructions of flip() were loads and stores on the stack.
inline int mirror_index_2(ITDS_2::Face_index f, int i, const ITDS_2& tds)
{
  return tds.opposite_index(f, i);
}

inline int mirror_index_1(ITDS_2::Face_index f, int i, const ITDS_2& tds)
{
  CGAL_precondition(i == 0 || i == 1);
  return 1 - index(tds.neighbor(f, i), tds.vertex(f, i == 0 ? 1 : 0), tds);
}
} // namespace ITDS_2_internal
/// \endcond

inline int mirror_index(ITDS_2::Face_index f, int i, const ITDS_2& tds)
{
  CGAL_precondition(tds.dimension() >= 1);
  return tds.dimension() == 2 ? ITDS_2_internal::mirror_index_2(f, i, tds)
                              : ITDS_2_internal::mirror_index_1(f, i, tds);
}

/// The vertex of \link PkgIndexedTriangulation2TDSFunctions `neighbor(f, i, tds)`\endlink opposite to `f`.
inline ITDS_2::Vertex_index mirror_vertex(ITDS_2::Face_index f, int i, const ITDS_2& tds)
{
  return tds.vertex(tds.neighbor(f, i), mirror_index(f, i, tds));
}

/// Makes `f0` and `f1` neighbors through their edges `i0` and `i1`.
inline void set_adjacency(ITDS_2::Face_index f0, int i0, ITDS_2::Face_index f1, int i1, ITDS_2& tds)
{
  CGAL_precondition(f0 != f1);
  tds.link(f0, i0, f1, i1);
}
/// @}

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {

template <bool yield_vertices>
class Around_vertex_iterator
  : public boost::iterator_facade<Around_vertex_iterator<yield_vertices>,
                                  std::conditional_t<yield_vertices, Vertex_index, Face_index>,
                                  boost::forward_traversal_tag,
                                  std::conditional_t<yield_vertices, Vertex_index, Face_index>>
{
  using TDS = Indexed_triangulation_data_structure_2;
  using Value = std::conditional_t<yield_vertices, Vertex_index, Face_index>;

public:
  Around_vertex_iterator() = default;
  Around_vertex_iterator(Vertex_index v, const TDS& tds, bool is_end)
    : tds_(&tds), v_(v), start_(tds.face(v)), cur_(start_),
      done_(is_end || !start_.is_valid())
  {}

private:
  friend class boost::iterator_core_access;

  Value dereference() const
  {
    if constexpr(yield_vertices)
      return tds_->vertex(cur_, ccw(CGAL::index(cur_, v_, *tds_)));
    else
      return cur_;
  }

  void increment()
  {
    CGAL_precondition(!done_);
    cur_ = tds_->neighbor(cur_, ccw(CGAL::index(cur_, v_, *tds_)));
    if(cur_ == start_) done_ = true;
  }

  // a full turn ends on the start face, so "done" is needed to tell end from begin
  bool equal(const Around_vertex_iterator& o) const
  { return done_ == o.done_ && (done_ || cur_ == o.cur_); }

  const TDS* tds_ = nullptr;
  Vertex_index v_;
  Face_index start_, cur_;
  bool done_ = true;
};

// The faces around `v`, counterclockwise, starting from `face(v)`: a full turn.
// Internal: the API is `faces_around_target()` of the BGL package.
inline Iterator_range<Around_vertex_iterator<false>>
faces_around_vertex(Vertex_index v, const Indexed_triangulation_data_structure_2& tds)
{
  CGAL_precondition(tds.dimension() == 2);
  return { Around_vertex_iterator<false>(v, tds, false), Around_vertex_iterator<false>(v, tds, true) };
}

// The vertices adjacent to `v`, counterclockwise.
// Internal: the API is `vertices_around_target()` of the BGL package.
inline Iterator_range<Around_vertex_iterator<true>>
vertices_around_vertex(Vertex_index v, const Indexed_triangulation_data_structure_2& tds)
{
  CGAL_precondition(tds.dimension() == 2);
  return { Around_vertex_iterator<true>(v, tds, false), Around_vertex_iterator<true>(v, tds, true) };
}

} // namespace ITDS_2_internal
/// \endcond

// ---------------------------------------------------------------------------
// The graph view (CGAL BGL package): halfedges and edges
// ---------------------------------------------------------------------------

/// \addtogroup PkgIndexedTriangulation2TDSGraph
/// The data structure as a graph of the \ref PkgBGL "CGAL BGL package". In
/// dimension 2 it is a closed surface: every halfedge has a face, and there is
/// no border. In dimension 1 the edges are the faces of the data structure,
/// as halfedges `Halfedge_index(f, 2)`, and only \link PkgIndexedTriangulation2TDSFunctions `vertices()`\endlink, \link PkgIndexedTriangulation2TDSGraph `edges()`\endlink,
/// \link PkgIndexedTriangulation2TDSGraph `source()`\endlink and \link PkgIndexedTriangulation2TDSGraph `target()`\endlink of an edge are defined. The functions on
/// halfedges require dimension 2.
///
/// The functions below are the ones a model of the graph concepts provides;
/// circulation around a vertex or a face (\link CGAL::halfedges_around_target() `halfedges_around_target()`\endlink,
/// \link CGAL::faces_around_target() `faces_around_target()`\endlink, \link CGAL::vertices_around_target() `vertices_around_target()`\endlink, ...),
/// \link CGAL::adjacent_vertices() `adjacent_vertices()`\endlink and the other higher-level functions come from the
/// BGL package, written once for all models.
/// @{

/// The source of `h`: `vertex(h.face(), ccw(h.index()))`.
inline ITDS_2::Vertex_index source(ITDS_2::Halfedge_index h, const ITDS_2& tds)
{ return tds.vertex(h.face(), ccw(h.index())); }

/// The target of `h`: `vertex(h.face(), cw(h.index()))`.
inline ITDS_2::Vertex_index target(ITDS_2::Halfedge_index h, const ITDS_2& tds)
{ return tds.vertex(h.face(), cw(h.index())); }

/// The next halfedge of the face of `h`.
inline ITDS_2::Halfedge_index next(ITDS_2::Halfedge_index h, const ITDS_2&)
{ return ITDS_2::Halfedge_index(h.face(), ccw(h.index())); }

/// The previous halfedge of the face of `h`.
inline ITDS_2::Halfedge_index prev(ITDS_2::Halfedge_index h, const ITDS_2&)
{ return ITDS_2::Halfedge_index(h.face(), cw(h.index())); }

/// The opposite halfedge, in `neighbor(h.face(), h.index())`.
/// \pre `dimension(tds) == 2`
inline ITDS_2::Halfedge_index opposite(ITDS_2::Halfedge_index h, const ITDS_2& tds)
{
  CGAL_precondition(tds.dimension() == 2);
  return ITDS_2::Halfedge_index(tds.neighbor(h.face(), h.index()), mirror_index(h.face(), h.index(), tds));
}

/// The edge of `h`, with `halfedge(edge(h, tds), tds) == h`.
inline ITDS_2::Edge_index edge(ITDS_2::Halfedge_index h, const ITDS_2& tds)
{
  if(tds.dimension() != 2) return ITDS_2::Edge_index(h, h);
  const ITDS_2::Halfedge_index o = opposite(h, tds);
  return ITDS_2::Edge_index(h, (std::min)(h, o));
}

/// The halfedge `e` was made from.
inline ITDS_2::Halfedge_index halfedge(ITDS_2::Edge_index e, const ITDS_2&) { return e.halfedge(); }

/// The source of `e`: the source of \link PkgIndexedTriangulation2TDSGraph `halfedge(e, tds)`\endlink.
inline ITDS_2::Vertex_index source(ITDS_2::Edge_index e, const ITDS_2& tds) { return source(e.halfedge(), tds); }

/// The target of `e`: the target of \link PkgIndexedTriangulation2TDSGraph `halfedge(e, tds)`\endlink.
inline ITDS_2::Vertex_index target(ITDS_2::Edge_index e, const ITDS_2& tds) { return target(e.halfedge(), tds); }

/// A halfedge with target `v`, in \link PkgIndexedTriangulation2TDSFunctions `face(v, tds)`\endlink; the null halfedge for an isolated vertex.
/// \pre `dimension(tds) == 2`
inline ITDS_2::Halfedge_index halfedge(ITDS_2::Vertex_index v, const ITDS_2& tds)
{
  CGAL_precondition(tds.dimension() == 2);
  const ITDS_2::Face_index f = tds.face(v);
  if(!f.is_valid()) return ITDS_2::Halfedge_index();
  return ITDS_2::Halfedge_index(f, ccw(index(f, v, tds)));
}

/// The halfedge `Halfedge_index(f, 0)` of `f`.
inline ITDS_2::Halfedge_index halfedge(ITDS_2::Face_index f, const ITDS_2&)
{ return ITDS_2::Halfedge_index(f, 0); }

/// The face of `h`: `h.face()`. There is no border.
inline ITDS_2::Face_index face(ITDS_2::Halfedge_index h, const ITDS_2&) { return h.face(); }

/// The number of halfedges of `f`: 3.
inline ITDS_2::size_type degree(ITDS_2::Face_index, const ITDS_2&) { return 3; }
/// @}

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {

// The halfedges of all faces of the data structure, whatever the dimension.
class Halfedge_iterator
  : public boost::iterator_facade<Halfedge_iterator, Halfedge_index,
                                  boost::bidirectional_traversal_tag, Halfedge_index>
{
  using TDS = Indexed_triangulation_data_structure_2;

public:
  Halfedge_iterator() = default;
  explicit Halfedge_iterator(TDS::Face_iterator f) : f_(f) {}

private:
  friend class boost::iterator_core_access;

  Halfedge_index dereference() const { return Halfedge_index(*f_, i_); }
  bool equal(const Halfedge_iterator& o) const { return f_ == o.f_ && i_ == o.i_; }
  void increment() { if(++i_ == 3) { i_ = 0; ++f_; } }
  void decrement() { if(i_ == 0) { --f_; i_ = 2; } else --i_; }

  TDS::Face_iterator f_;
  int i_ = 0;
};

// The edges: in dimension 2 the halfedges smaller than their opposite, in
// dimension 1 the halfedges `(f, 2)`.
class Edge_iterator
  : public boost::iterator_facade<Edge_iterator, Edge_index,
                                  boost::forward_traversal_tag, Edge_index>
{
  using TDS = Indexed_triangulation_data_structure_2;

public:
  Edge_iterator() = default;
  Edge_iterator(Halfedge_iterator cur, Halfedge_iterator end, const TDS& tds)
    : cur_(cur), end_(end), tds_(&tds) { skip(); }

private:
  friend class boost::iterator_core_access;

  bool keep(Halfedge_index h) const
  {
    if(tds_->dimension() == 1) return h.index() == 2;
    return h < opposite(h, *tds_);
  }
  void skip() { while(cur_ != end_ && !keep(*cur_)) ++cur_; }

  Edge_index dereference() const { return Edge_index(*cur_, *cur_); }
  bool equal(const Edge_iterator& o) const { return cur_ == o.cur_; }
  void increment() { ++cur_; skip(); }

  Halfedge_iterator cur_, end_;
  const TDS* tds_ = nullptr;
};

} // namespace ITDS_2_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2TDSGraph
/// @{

/// The halfedges; empty unless `dimension(tds) == 2`.
inline Iterator_range<ITDS_2_internal::Halfedge_iterator> halfedges(const ITDS_2& tds)
{
  using I = ITDS_2_internal::Halfedge_iterator;
  const I end(tds.faces().end());
  return make_range(tds.dimension() == 2 ? I(tds.faces().begin()) : end, end);
}

/// The edges, each one once; empty if `dimension(tds) < 1`.
inline Iterator_range<ITDS_2_internal::Edge_iterator> edges(const ITDS_2& tds)
{
  using H = ITDS_2_internal::Halfedge_iterator;
  using I = ITDS_2_internal::Edge_iterator;
  const H end(tds.faces().end());
  const H begin = tds.dimension() >= 1 ? H(tds.faces().begin()) : end;
  return make_range(I(begin, end, tds), I(end, end, tds));
}

/// An upper bound of the halfedge indices: `3 * num_faces(tds)`.
inline ITDS_2::size_type num_halfedges(const ITDS_2& tds) { return 3 * num_faces(tds); }

/// An upper bound of the edge indices: `3 * num_faces(tds)`. The index of an
/// edge is the smaller index of its two halfedges, so the bound is twice the
/// number of edges.
inline ITDS_2::size_type num_edges(const ITDS_2& tds) { return 3 * num_faces(tds); }
/// @}

} // namespace CGAL

/// \cond SKIP_IN_MANUAL
namespace boost {

template <>
struct graph_traits<CGAL::Indexed_triangulation_data_structure_2>
{
private:
  using G = CGAL::Indexed_triangulation_data_structure_2;
  struct ITDS_2_traversal_category : public virtual bidirectional_graph_tag,
                                     public virtual vertex_list_graph_tag,
                                     public virtual edge_list_graph_tag,
                                     public virtual adjacency_graph_tag {};
public:
  using vertex_descriptor      = G::Vertex_index;
  using halfedge_descriptor    = G::Halfedge_index;
  using edge_descriptor        = G::Edge_index;
  using face_descriptor        = G::Face_index;

  using directed_category      = undirected_tag;
  using edge_parallel_category = disallow_parallel_edge_tag;
  using traversal_category     = ITDS_2_traversal_category;

  using vertex_iterator        = G::Vertex_iterator;
  using halfedge_iterator      = CGAL::ITDS_2_internal::Halfedge_iterator;
  using edge_iterator          = CGAL::ITDS_2_internal::Edge_iterator;
  using face_iterator          = G::Face_iterator;
  using out_edge_iterator      = CGAL::Out_edge_iterator<G>;
  using in_edge_iterator       = CGAL::In_edge_iterator<G>;
  using adjacency_iterator     = CGAL::Vertex_around_target_iterator<G>;

  using vertices_size_type     = G::size_type;
  using halfedges_size_type    = G::size_type;
  using edges_size_type        = G::size_type;
  using faces_size_type        = G::size_type;
  using degree_size_type       = G::size_type;

  static vertex_descriptor   null_vertex()   { return vertex_descriptor(); }
  static halfedge_descriptor null_halfedge() { return halfedge_descriptor(); }
  static face_descriptor     null_face()     { return face_descriptor(); }
};

template <>
struct graph_traits<const CGAL::Indexed_triangulation_data_structure_2>
  : graph_traits<CGAL::Indexed_triangulation_data_structure_2> {};

} // namespace boost
/// \endcond

namespace CGAL {

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {

// The functions of the graph concepts which only depend on the halfedge
// navigation: written once, for the data structure and for the triangulations.

template <class G>
std::pair<typename boost::graph_traits<G>::halfedge_descriptor, bool>
halfedge_between(typename boost::graph_traits<G>::vertex_descriptor u,
                 typename boost::graph_traits<G>::vertex_descriptor v, const G& g)
{
  using H = typename boost::graph_traits<G>::halfedge_descriptor;
  const H h0 = halfedge(v, g);
  if(h0 != H())
    for(H h : halfedges_around_target(h0, g))
      if(source(h, g) == u) return { h, true };
  return { H(), false };
}

template <class G>
typename boost::graph_traits<G>::degree_size_type
vertex_degree(typename boost::graph_traits<G>::vertex_descriptor v, const G& g)
{
  using H = typename boost::graph_traits<G>::halfedge_descriptor;
  const H h0 = halfedge(v, g);
  typename boost::graph_traits<G>::degree_size_type n = 0;
  if(h0 != H())
    for(H h : halfedges_around_target(h0, g)) { CGAL_USE(h); ++n; }
  return n;
}

template <class G>
Iterator_range<Out_edge_iterator<G>>
out_edges_of(typename boost::graph_traits<G>::vertex_descriptor v, const G& g)
{
  const auto h = halfedge(v, g);
  return make_range(Out_edge_iterator<G>(h, g), Out_edge_iterator<G>(h, g, 1));
}

template <class G>
Iterator_range<In_edge_iterator<G>>
in_edges_of(typename boost::graph_traits<G>::vertex_descriptor v, const G& g)
{
  const auto h = halfedge(v, g);
  return make_range(In_edge_iterator<G>(h, g), In_edge_iterator<G>(h, g, 1));
}


} // namespace ITDS_2_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2TDSGraph
/// @{

/// The halfedge from `u` to `v`, and whether it exists.
/// \pre `dimension(tds) == 2`
inline std::pair<ITDS_2::Halfedge_index, bool>
halfedge(ITDS_2::Vertex_index u, ITDS_2::Vertex_index v, const ITDS_2& tds)
{ return ITDS_2_internal::halfedge_between(u, v, tds); }

/// The edge between `u` and `v`, made from the halfedge from `u` to `v`, and whether it exists.
/// \pre `dimension(tds) == 2`
inline std::pair<ITDS_2::Edge_index, bool>
edge(ITDS_2::Vertex_index u, ITDS_2::Vertex_index v, const ITDS_2& tds)
{
  const auto [h, found] = halfedge(u, v, tds);
  return { found ? edge(h, tds) : ITDS_2::Edge_index(), found };
}

/// The number of edges incident to `v`.
/// \pre `dimension(tds) == 2`
inline ITDS_2::size_type degree(ITDS_2::Vertex_index v, const ITDS_2& tds)
{ return ITDS_2_internal::vertex_degree(v, tds); }
/// Same as \link PkgIndexedTriangulation2TDSGraph `degree(v, tds)`\endlink.
inline ITDS_2::size_type out_degree(ITDS_2::Vertex_index v, const ITDS_2& tds) { return degree(v, tds); }
/// Same as \link PkgIndexedTriangulation2TDSGraph `degree(v, tds)`\endlink.
inline ITDS_2::size_type in_degree(ITDS_2::Vertex_index v, const ITDS_2& tds)  { return degree(v, tds); }

/// The edges incident to `v`, with `v` as source.
/// \pre `dimension(tds) == 2`
inline Iterator_range<Out_edge_iterator<ITDS_2>> out_edges(ITDS_2::Vertex_index v, const ITDS_2& tds)
{ return ITDS_2_internal::out_edges_of(v, tds); }

/// The edges incident to `v`, with `v` as target.
/// \pre `dimension(tds) == 2`
inline Iterator_range<In_edge_iterator<ITDS_2>> in_edges(ITDS_2::Vertex_index v, const ITDS_2& tds)
{ return ITDS_2_internal::in_edges_of(v, tds); }

/// @}

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {

// The index of a descriptor, as a readable property map: the vertex, face and
// halfedge indices, and the edge index (the smaller index of its halfedges).
template <class Key>
struct Index_property_map
{
  using key_type   = Key;
  using value_type = std::uint32_t;
  using reference  = std::uint32_t;
  using category   = boost::readable_property_map_tag;

  friend value_type get(Index_property_map, Key k) { return k.idx(); }
};

template <class Tag, class G> struct Index_tag_key;
template <class G> struct Index_tag_key<boost::vertex_index_t, G>   { using type = typename boost::graph_traits<G>::vertex_descriptor; };
template <class G> struct Index_tag_key<boost::halfedge_index_t, G> { using type = typename boost::graph_traits<G>::halfedge_descriptor; };
template <class G> struct Index_tag_key<boost::edge_index_t, G>     { using type = typename boost::graph_traits<G>::edge_descriptor; };
template <class G> struct Index_tag_key<boost::face_index_t, G>     { using type = typename boost::graph_traits<G>::face_descriptor; };

template <class Tag> struct Is_index_tag : std::false_type {};
template <> struct Is_index_tag<boost::vertex_index_t>   : std::true_type {};
template <> struct Is_index_tag<boost::halfedge_index_t> : std::true_type {};
template <> struct Is_index_tag<boost::edge_index_t>     : std::true_type {};
template <> struct Is_index_tag<boost::face_index_t>     : std::true_type {};

} // namespace ITDS_2_internal
/// \endcond

} // namespace CGAL

/// \cond SKIP_IN_MANUAL
namespace boost {

template <class Tag>
struct property_map<CGAL::Indexed_triangulation_data_structure_2, Tag,
                    std::enable_if_t<CGAL::ITDS_2_internal::Is_index_tag<Tag>::value>>
{
  using type = CGAL::ITDS_2_internal::Index_property_map<
    typename CGAL::ITDS_2_internal::Index_tag_key<Tag, CGAL::Indexed_triangulation_data_structure_2>::type>;
  using const_type = type;
};

template <class Tag>
struct property_map<const CGAL::Indexed_triangulation_data_structure_2, Tag,
                    std::enable_if_t<CGAL::ITDS_2_internal::Is_index_tag<Tag>::value>>
  : property_map<CGAL::Indexed_triangulation_data_structure_2, Tag> {};

} // namespace boost
/// \endcond

namespace CGAL {

/// \cond SKIP_IN_MANUAL
template <> struct graph_has_property<Indexed_triangulation_data_structure_2, boost::vertex_index_t>   : Tag_true {};
template <> struct graph_has_property<Indexed_triangulation_data_structure_2, boost::halfedge_index_t> : Tag_true {};
template <> struct graph_has_property<Indexed_triangulation_data_structure_2, boost::edge_index_t>     : Tag_true {};
template <> struct graph_has_property<Indexed_triangulation_data_structure_2, boost::face_index_t>     : Tag_true {};
/// \endcond

/// \addtogroup PkgIndexedTriangulation2TDSGraph
/// @{

/// The index property maps, for the tags `boost::vertex_index`,
/// `boost::halfedge_index`, `boost::edge_index` and `boost::face_index`: the
/// index of a descriptor, smaller than \link PkgIndexedTriangulation2TDSFunctions `num_vertices()`\endlink, \link PkgIndexedTriangulation2TDSGraph `num_halfedges()`\endlink,
/// \link PkgIndexedTriangulation2TDSGraph `num_edges()`\endlink and \link PkgIndexedTriangulation2TDSFunctions `num_faces()`\endlink. The index of an edge is the smaller index
/// of its two halfedges.
template <class Tag, std::enable_if_t<ITDS_2_internal::Is_index_tag<Tag>::value, int> = 0>
typename boost::property_map<ITDS_2, Tag>::const_type get(Tag, const ITDS_2&) { return {}; }

/// \cond SKIP_IN_MANUAL
template <class Tag, std::enable_if_t<ITDS_2_internal::Is_index_tag<Tag>::value, int> = 0>
std::uint32_t get(Tag, const ITDS_2&, typename ITDS_2_internal::Index_tag_key<Tag, ITDS_2>::type k)
{ return k.idx(); }
/// \endcond
/// @}

/*!
\ingroup PkgIndexedTriangulation2TDS

The visitor which does nothing: the default visitor of the combinatorial
operations, and a convenient base class for visitors which only need some of
the hooks.

Combinatorial operations only update the connectivity. Data stored per face
*position*, per vertex position (e.g. periodic offsets) or per edge position
(e.g. constrained edge flags), usually in a face property of type
`std::array<T, 3>`, must follow the vertices and edges as they move between
positions. Each operation therefore takes a visitor, called once after the
change of connectivity, with which the old values of the old faces can still
be read. The concept `TriangulationDataStructureVisitor_2` documents, for each
hook, where every vertex and edge position goes.

\cgalModels{TriangulationDataStructureVisitor_2}
*/
struct No_tds_visitor
{
  /// \cond SKIP_IN_MANUAL
  template <class V> void after_add_vertex(V) {}
  template <class F> void after_insert_in_face(F, F, F) {}
  template <class F> void after_insert_in_edge(F, int, F, int, F, F) {}
  template <class F> void after_flip(F, int, F, int) {}
  template <class F> void after_detach_degree_3(F, int, F, int, F, int) {}
  template <class F> void after_detach_vertex_1(F, F) {}
  template <class F> void after_reorient(F) {}
  template <class F> void after_copy_face(F, F) {}
  template <class F> void after_insert_in_edge_1(F, F) {}
  /// \endcond
};

/*!
\ingroup PkgIndexedTriangulation2TDS
A visitor which calls the hooks of several visitors in turn.
\cgalModels{TriangulationDataStructureVisitor_2}
*/
template <class... Visitors>
struct Compose_tds_visitor
{
  /// \cond SKIP_IN_MANUAL
  std::tuple<Visitors...> vis;

  template <class V> void after_add_vertex(V v)
  { std::apply([&](auto&... x) { (x.after_add_vertex(v), ...); }, vis); }
  template <class F> void after_insert_in_face(F f, F f1, F f2)
  { std::apply([&](auto&... v) { (v.after_insert_in_face(f, f1, f2), ...); }, vis); }
  template <class F> void after_insert_in_edge(F f, int i, F n, int ni, F g, F h)
  { std::apply([&](auto&... v) { (v.after_insert_in_edge(f, i, n, ni, g, h), ...); }, vis); }
  template <class F> void after_flip(F f, int i, F n, int ni)
  { std::apply([&](auto&... v) { (v.after_flip(f, i, n, ni), ...); }, vis); }
  template <class F> void after_detach_degree_3(F f, int i, F f1, int j1, F f2, int j2)
  { std::apply([&](auto&... v) { (v.after_detach_degree_3(f, i, f1, j1, f2, j2), ...); }, vis); }
  template <class F> void after_detach_vertex_1(F f, F g)
  { std::apply([&](auto&... v) { (v.after_detach_vertex_1(f, g), ...); }, vis); }
  template <class F> void after_reorient(F f)
  { std::apply([&](auto&... v) { (v.after_reorient(f), ...); }, vis); }
  template <class F> void after_copy_face(F g, F f)
  { std::apply([&](auto&... v) { (v.after_copy_face(g, f), ...); }, vis); }
  template <class F> void after_insert_in_edge_1(F f, F g)
  { std::apply([&](auto&... v) { (v.after_insert_in_edge_1(f, g), ...); }, vis); }
  /// \endcond
};

/// \ingroup PkgIndexedTriangulation2TDS
/// Makes a `Compose_tds_visitor` of copies of the visitors `v`.
template <class... Visitors>
Compose_tds_visitor<std::decay_t<Visitors>...> compose_tds_visitors(Visitors&&... v)
{ return { std::make_tuple(std::forward<Visitors>(v)...) }; }

/// \cond SKIP_IN_MANUAL
namespace ITDS_2_internal {
// The vertex of an insertion: `existing` if it is an isolated vertex to
// reuse (e.g. a hidden vertex becoming visible), a new vertex otherwise.
inline Vertex_index new_or_existing(Indexed_triangulation_data_structure_2& tds, Vertex_index existing)
{
  if(existing == Vertex_index()) return tds.add_vertex();
  CGAL_precondition(tds.has_valid_index(existing) && !tds.is_removed(existing) &&
                    tds.face(existing) == Face_index());
  return existing;
}
} // namespace ITDS_2_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2TDSOperations
/// The operations which change the combinatorics. Each one takes a visitor,
/// a model of `TriangulationDataStructureVisitor_2`, which is told how the
/// vertex and edge positions of the faces moved.
/// @{

/// Builds the boundary of a tetrahedron on four new vertices: the smallest
/// data structure of dimension 2 which is a simplicial complex.
/// \pre the data structure is empty
inline ITDS_2::Face_index create_tetrahedron(ITDS_2& tds)
{
  CGAL_precondition(tds.number_of_vertices() == 0 && tds.number_of_faces() == 0);
  using V = ITDS_2::Vertex_index;
  using F = ITDS_2::Face_index;

  const V v0 = tds.add_vertex(), v1 = tds.add_vertex(),
          v2 = tds.add_vertex(), v3 = tds.add_vertex();

  // face k is opposite to vertex k of the tetrahedron, all ccw seen from outside
  const F f0 = tds.add_face(v1, v2, v3);
  const F f1 = tds.add_face(v0, v3, v2);
  const F f2 = tds.add_face(v0, v1, v3);
  const F f3 = tds.add_face(v0, v2, v1);

  auto link = [&](F f) {
    for(int i = 0; i < 3; ++i) {
      // the neighbor opposite to vertex i is the face opposite to the
      // tetrahedron vertex that is not in f
      const V a = tds.vertex(f, ccw(i)), b = tds.vertex(f, cw(i));
      for(F g : { f0, f1, f2, f3 })
        if(g != f && has_vertex(g, a, tds) && has_vertex(g, b, tds))
          tds.set_neighbor(f, i, g);
    }
  };
  for(F f : { f0, f1, f2, f3 }) link(f);

  tds.set_face(v0, f1);
  tds.set_face(v1, f0);
  tds.set_face(v2, f0);
  tds.set_face(v3, f0);
  tds.set_dimension(2);
  tds.update_opposite_indices();
  return f0;
}

/// Splits `f` in three around a new vertex, which is returned. If `existing`
/// is an isolated vertex, it is used instead of a new vertex.
/// \pre `dimension(tds) == 2`
template <class Visitor = No_tds_visitor>
ITDS_2::Vertex_index insert_in_face(ITDS_2::Face_index f, ITDS_2& tds, Visitor&& vis = Visitor(),
                                    ITDS_2::Vertex_index existing = ITDS_2::Vertex_index())
{
  CGAL_precondition(tds.dimension() == 2);
  using F = ITDS_2::Face_index;

  const auto v  = ITDS_2_internal::new_or_existing(tds, existing);
  vis.after_add_vertex(v);
  const auto v0 = tds.vertex(f, 0), v1 = tds.vertex(f, 1), v2 = tds.vertex(f, 2);
  const F n1 = tds.neighbor(f, 1), n2 = tds.neighbor(f, 2);
  const int i1 = ITDS_2_internal::mirror_index_2(f, 1, tds), i2 = ITDS_2_internal::mirror_index_2(f, 2, tds);

  const F f1 = tds.add_face(v0, v, v2);
  const F f2 = tds.add_face(v0, v1, v);

  tds.set_vertex(f, 0, v);
  tds.link(f1, 0, f, 1);
  tds.link(f2, 0, f, 2);
  tds.link(f1, 2, f2, 1);
  tds.link(f1, 1, n1, i1);
  tds.link(f2, 2, n2, i2);

  if(tds.face(v0) == f) tds.set_face(v0, f2);
  tds.set_face(v, f);
  vis.after_insert_in_face(f, f1, f2);
  return v;
}

/// Flips the edge `(f, i)`: the two faces sharing it are replaced by the two
/// faces sharing the other diagonal of their union.
/// \pre `dimension(tds) == 2`
template <class Visitor = No_tds_visitor>
void flip(ITDS_2::Face_index f, int i, ITDS_2& tds, Visitor&& vis = Visitor())
{
  CGAL_precondition(tds.dimension() == 2);
  using F = ITDS_2::Face_index;

  const F n = tds.neighbor(f, i);
  const int ni = ITDS_2_internal::mirror_index_2(f, i, tds);
  const auto v_cw = tds.vertex(f, cw(i)), v_ccw = tds.vertex(f, ccw(i));

  const F tr = tds.neighbor(f, ccw(i));
  const int tri = ITDS_2_internal::mirror_index_2(f, ccw(i), tds);
  const F bl = tds.neighbor(n, ccw(ni));
  const int bli = ITDS_2_internal::mirror_index_2(n, ccw(ni), tds);

  tds.set_vertex(f, cw(i), tds.vertex(n, ni));
  tds.set_vertex(n, cw(ni), tds.vertex(f, i));

  tds.link(f, i, bl, bli);
  tds.link(f, ccw(i), n, ccw(ni));
  tds.link(n, ni, tr, tri);

  if(tds.face(v_cw) == f)  tds.set_face(v_cw, n);
  if(tds.face(v_ccw) == n) tds.set_face(v_ccw, f);
  vis.after_flip(f, i, n, ni);
}

/// Swaps the vertices 0 and 1, and the neighbors 0 and 1, of `f`.
/// \note In dimension 2 the opposite indices of the neighbors are not updated:
/// this is for building, before `update_opposite_indices()`.
template <class Visitor = No_tds_visitor>
void reorient(ITDS_2::Face_index f, ITDS_2& tds, Visitor&& vis = Visitor())
{
  const auto v0 = tds.vertex(f, 0);
  tds.set_vertex(f, 0, tds.vertex(f, 1));
  tds.set_vertex(f, 1, v0);
  const auto n0 = tds.neighbor(f, 0);
  tds.set_neighbor(f, 0, tds.neighbor(f, 1));
  tds.set_neighbor(f, 1, n0);
  vis.after_reorient(f);
}

/// Splits the edge `(f, i)` with a new vertex, which is returned: in
/// dimension 2 its two faces are split in two. In dimension 1 the edge is
/// the face itself and `i` must be 2. If `existing` is an isolated vertex,
/// it is used instead of a new vertex.
template <class Visitor = No_tds_visitor>
ITDS_2::Vertex_index insert_in_edge(ITDS_2::Face_index f, int i, ITDS_2& tds, Visitor&& vis = Visitor(),
                                    ITDS_2::Vertex_index existing = ITDS_2::Vertex_index())
{
  using F = ITDS_2::Face_index;
  CGAL_precondition(tds.dimension() == 1 || tds.dimension() == 2);

  if(tds.dimension() == 1) {
    CGAL_precondition(i == 2);
    const auto v  = ITDS_2_internal::new_or_existing(tds, existing);
    vis.after_add_vertex(v);
    const F ff    = tds.neighbor(f, 0);
    const auto vv = tds.vertex(f, 1);
    const F g     = tds.add_face(v, vv);
    tds.set_neighbor(g, 0, ff);
    tds.set_neighbor(g, 1, f);
    tds.set_vertex(f, 1, v);
    tds.set_neighbor(f, 0, g);
    tds.set_neighbor(ff, 1, g);
    tds.set_face(v, g);
    tds.set_face(vv, ff);
    vis.after_insert_in_edge_1(f, g);
    return v;
  }

  // dimension 2: the two faces of the edge are split in two
  const F n = tds.neighbor(f, i);
  const int ni = mirror_index(f, i, tds);
  const auto u = tds.vertex(f, i), a = tds.vertex(f, ccw(i)), b = tds.vertex(f, cw(i));
  const auto w = tds.vertex(n, ni);
  const F fa = tds.neighbor(f, ccw(i)), nb = tds.neighbor(n, ccw(ni));
  const int ia = mirror_index(f, ccw(i), tds), ib = mirror_index(n, ccw(ni), tds);

  const auto v = ITDS_2_internal::new_or_existing(tds, existing);
  vis.after_add_vertex(v);
  const F g = tds.add_face(u, v, b);
  const F h = tds.add_face(w, v, a);

  tds.set_vertex(f, cw(i), v);
  tds.set_vertex(n, cw(ni), v);

  tds.link(f, i, h, 0);
  tds.link(f, ccw(i), g, 2);
  tds.link(g, 0, n, ni);
  tds.link(n, ccw(ni), h, 2);
  tds.link(g, 1, fa, ia);
  tds.link(h, 1, nb, ib);

  tds.set_face(v, f);
  if(tds.face(b) == f) tds.set_face(b, g);
  if(tds.face(a) == n) tds.set_face(a, h);
  vis.after_insert_in_edge(f, i, n, ni, g, h);
  return v;
}

/// Detaches the vertex `x` of degree 3: its three incident faces are merged
/// into one, which is returned. `x` stays in the data structure as an
/// isolated vertex (`face(x)` is null), so that it can be kept, e.g. as a
/// hidden vertex of a regular triangulation, or removed.
/// \pre `dimension(tds) == 2` and `degree(x, tds) == 3`
template <class Visitor = No_tds_visitor>
ITDS_2::Face_index detach_degree_3(ITDS_2::Vertex_index x, ITDS_2& tds, Visitor&& vis = Visitor())
{
  using F = ITDS_2::Face_index;
  CGAL_precondition(tds.dimension() == 2 && degree(x, tds) == 3);

  const F f = tds.face(x);
  const int i = index(f, x, tds);
  const auto a = tds.vertex(f, ccw(i)), b = tds.vertex(f, cw(i));
  const F f1 = tds.neighbor(f, ccw(i)), f2 = tds.neighbor(f, cw(i));
  const int j1 = index(f1, x, tds), j2 = index(f2, x, tds);
  const auto c = tds.vertex(f1, cw(j1));
  const F o1 = tds.neighbor(f1, j1), o2 = tds.neighbor(f2, j2);
  const int k1 = mirror_index(f1, j1, tds), k2 = mirror_index(f2, j2, tds);

  tds.set_vertex(f, i, c);
  tds.link(f, ccw(i), o1, k1);
  tds.link(f, cw(i), o2, k2);
  for(auto y : { a, b, c })
    if(tds.face(y) == f1 || tds.face(y) == f2) tds.set_face(y, f);
  tds.set_face(x, F());

  vis.after_detach_degree_3(f, i, f1, j1, f2, j2);
  tds.remove_face(f1);
  tds.remove_face(f2);
  return f;
}

/// Removes the vertex `x` of degree 3 and returns the merged face.
template <class Visitor = No_tds_visitor>
ITDS_2::Face_index remove_degree_3(ITDS_2::Vertex_index x, ITDS_2& tds, Visitor&& vis = Visitor())
{
  const auto f = detach_degree_3(x, tds, vis);
  tds.remove_vertex(x);
  return f;
}

/// In dimension 1, detaches the vertex `x`: its two incident edges are
/// merged into one, which is returned. `x` becomes an isolated vertex.
template <class Visitor = No_tds_visitor>
ITDS_2::Face_index detach_vertex_1(ITDS_2::Vertex_index x, ITDS_2& tds, Visitor&& vis = Visitor())
{
  using F = ITDS_2::Face_index;
  CGAL_precondition(tds.dimension() == 1);

  const F f = tds.face(x);
  const int k = index(f, x, tds), o = 1 - k;
  const F g = tds.neighbor(f, o);           // the other edge incident to x
  CGAL_assertion(tds.vertex(g, o) == x);
  const auto y = tds.vertex(g, k);
  const F outer = tds.neighbor(g, o);

  tds.set_vertex(f, k, y);
  tds.set_neighbor(f, o, outer);
  tds.set_neighbor(outer, k, f);
  if(tds.face(y) == g) tds.set_face(y, f);
  tds.set_face(x, F());

  vis.after_detach_vertex_1(f, g);
  tds.remove_face(g);
  return f;
}

/// Adds a vertex `v` "outside the affine hull" and raises the dimension by
/// one. The new data structure is the star of the old one from `v` and from
/// `w` (geometrically, `w` is the infinite vertex); `w` is ignored when the
/// resulting dimension is below 1. `orient` selects the orientation of the
/// result. This is `Triangulation_data_structure_2::insert_dim_up()`.
/// \pre `dimension(tds) < 2`
template <class Visitor = No_tds_visitor>
ITDS_2::Vertex_index insert_dim_up(ITDS_2& tds,
                                   ITDS_2::Vertex_index w = ITDS_2::Vertex_index(),
                                   bool orient = true,
                                   Visitor&& vis = Visitor(),
                                   ITDS_2::Vertex_index existing = ITDS_2::Vertex_index())
{
  using F = ITDS_2::Face_index;
  CGAL_precondition(tds.dimension() < 2);

  const auto v = ITDS_2_internal::new_or_existing(tds, existing);
  vis.after_add_vertex(v);
  const int dim = tds.dimension() + 1;
  tds.set_dimension(dim);

  switch(dim) {
  case -1: {
    const F f = tds.add_face(v);
    tds.set_face(v, f);
    break;
  }
  case 0: {
    const F f1 = *faces(tds).begin();
    const F f2 = tds.add_face(v);
    set_adjacency(f1, 0, f2, 0, tds);
    tds.set_face(v, f2);
    break;
  }
  default: { // 1 or 2
    const std::vector<F> old(faces(tds).begin(), faces(tds).end());
    std::vector<F> flat;

    for(F f : old) {
      const F g = tds.add_face(tds.vertex(f, 0), tds.vertex(f, 1), tds.vertex(f, 2));
      for(int j = 0; j < 3; ++j) tds.set_neighbor(g, j, tds.neighbor(f, j));
      vis.after_copy_face(g, f);
      tds.set_vertex(f, dim, v);
      tds.set_vertex(g, dim, w);
      set_adjacency(f, dim, g, dim, tds);
      if(has_vertex(f, w, tds)) flat.push_back(g);    // g has w twice
    }

    for(F f : old) {
      const F g = tds.neighbor(f, dim);
      for(int j = 0; j < dim; ++j)
        tds.set_neighbor(g, j, tds.neighbor(tds.neighbor(f, j), dim));
    }

    if(dim == 1) {
      if(orient) { reorient(old[0], tds, vis); reorient(tds.neighbor(old[1], 1), tds, vis); }
      else       { reorient(tds.neighbor(old[0], 1), tds, vis); reorient(old[1], tds, vis); }
    } else {
      for(F f : old) reorient(orient ? tds.neighbor(f, 2) : f, tds, vis);
    }

    for(F g : flat) {
      const int j = (tds.vertex(g, 0) == w) ? 0 : 1;
      const F f1 = tds.neighbor(g, dim), f2 = tds.neighbor(g, j);
      // the flat face has a repeated vertex: find indices by face, not by vertex
      set_adjacency(f1, index(f1, g, tds), f2, index(f2, g, tds), tds);
      tds.remove_face(g);
    }

    tds.set_face(v, old[0]);
    if(dim == 2) tds.update_opposite_indices();
    break;
  }
  }
  return v;
}

/// The first vertex of an empty data structure, which gets dimension -1.
inline ITDS_2::Vertex_index insert_first(ITDS_2& tds)
{
  CGAL_precondition(tds.dimension() == -2);
  return insert_dim_up(tds);
}

/// @}

/// \ingroup PkgIndexedTriangulation2TDSFunctions
/// Checks the combinatorial validity, for all dimensions: incidences,
/// reciprocal adjacencies, consistent orientations, and in dimension 2 that
/// the data structure is a closed surface of the given Euler characteristic
/// (2 for a sphere, which the plane with an infinite vertex is; 0 for a
/// torus). Isolated vertices are allowed and not counted.
inline bool is_valid(const ITDS_2& tds, bool verbose = false, int euler_characteristic = 2)
{
  auto fail = [&](const char* msg, auto e) {
    if(verbose) std::cerr << "ITDS_2::is_valid(): " << msg << " (" << e << ")\n";
    return false;
  };

  const int dim = tds.dimension();
  std::size_t nv = 0;
  const std::size_t nf = tds.number_of_faces();

  for(auto v : vertices(tds)) {
    const auto f = tds.face(v);
    if(f == ITDS_2::null_face()) continue;   // isolated
    ++nv;
    if(!tds.has_valid_index(f) || tds.is_removed(f)) return fail("invalid incident face", v);
    if(!has_vertex(f, v, tds)) return fail("incident face does not contain vertex", v);
  }
  for(auto f : faces(tds))
    for(int i = 0; i <= (std::max)(dim, 0); ++i) {
      const auto v = tds.vertex(f, i);
      if(!tds.has_valid_index(v) || tds.is_removed(v) || tds.face(v) == ITDS_2::null_face())
        return fail("face with an invalid or isolated vertex", f);
    }

  if(dim == -2) return (nv == 0 && nf == 0) || fail("non empty TDS of dimension -2", nv);

  if(dim == -1) return (nv == 1 && nf == 1) || fail("dimension -1 needs 1 vertex and 1 face", nv);

  if(dim == 0) {
    if(nv != 2 || nf != 2) return fail("dimension 0 needs 2 vertices and 2 faces", nv);
    for(auto f : faces(tds)) {
      const auto n = tds.neighbor(f, 0);
      if(!tds.has_valid_index(n) || n == f || tds.neighbor(n, 0) != f)
        return fail("bad adjacency in dimension 0", f);
    }
    return true;
  }

  if(dim == 1) {
    for(auto f : faces(tds)) {
      for(int i = 0; i < 2; ++i) {
        const auto v = tds.vertex(f, i);
        const auto n = tds.neighbor(f, i);
        if(!tds.has_valid_index(v) || tds.is_removed(v)) return fail("invalid vertex in edge", f);
        if(!tds.has_valid_index(n) || tds.is_removed(n) || n == f) return fail("invalid neighbor in edge", f);
        if(!has_vertex(n, tds.vertex(f, 1 - i), tds)) return fail("neighbor does not share vertex", f);
        if(tds.neighbor(n, mirror_index(f, i, tds)) != f) return fail("non reciprocal adjacency", f);
      }
      if(tds.vertex(f, 0) == tds.vertex(f, 1)) return fail("degenerate edge", f);
    }
    return (nf == nv) || fail("a 1D TDS must be a cycle, #faces =", nf);
  }

  for(auto f : faces(tds)) {
    for(int i = 0; i < 3; ++i) {
      const auto v = tds.vertex(f, i);
      const auto n = tds.neighbor(f, i);
      if(!tds.has_valid_index(v) || tds.is_removed(v)) return fail("invalid vertex in face", f);
      if(!tds.has_valid_index(n) || tds.is_removed(n)) return fail("invalid neighbor in face", f);
      if(n == f) return fail("face is its own neighbor", f);
      const int j = mirror_index(f, i, tds);
      if(tds.neighbor(n, j) != f) return fail("non reciprocal adjacency", f);
      if(tds.opposite_index(n, j) != i) return fail("non reciprocal opposite index", f);
      if(tds.vertex(n, cw(j)) != tds.vertex(f, ccw(i)) ||
         tds.vertex(n, ccw(j)) != tds.vertex(f, cw(i)))
        return fail("inconsistent orientation with neighbor", f);
    }
  }

  // Euler relation v - e + f = chi with 2e = 3f, i.e. f = 2v - 2 chi
  if(long(nf) != 2 * long(nv) - 2 * euler_characteristic)
    return fail("Euler relation not satisfied, #faces =", tds.number_of_faces());

  return true;
}

} // namespace CGAL

namespace std {

template <>
struct hash<CGAL::ITDS_2_internal::Vertex_index>
{
  std::size_t operator()(const CGAL::ITDS_2_internal::Vertex_index& v) const { return hash_value(v); }
};

template <>
struct hash<CGAL::ITDS_2_internal::Face_index>
{
  std::size_t operator()(const CGAL::ITDS_2_internal::Face_index& f) const { return hash_value(f); }
};

template <>
struct hash<CGAL::ITDS_2_internal::Halfedge_index>
{
  std::size_t operator()(const CGAL::ITDS_2_internal::Halfedge_index& h) const { return hash_value(h); }
};

template <>
struct hash<CGAL::ITDS_2_internal::Edge_index>
{
  std::size_t operator()(const CGAL::ITDS_2_internal::Edge_index& e) const { return hash_value(e); }
};

} // namespace std

#endif // CGAL_INDEXED_TRIANGULATION_DATA_STRUCTURE_2_H
