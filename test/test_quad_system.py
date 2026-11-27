import pytest

from test_fold import find_isomorphism, sample_maps


def all_isomorphisms(A, B):
    avp, afp = A.vertex_permutation(copy=False), A.face_permutation(copy=False)
    bvp, bfp = B.vertex_permutation(copy=False), B.face_permutation(copy=False)
    AH, BH = list(A.half_edges()), list(B.half_edges())
    out = []
    if len(AH) != len(BH):
        return out
    for k0 in BH:
        h0 = AH[0]
        f = {h0: k0}
        todo = [h0]
        ok = True
        while todo and ok:
            x = todo.pop()
            for xx, kk in ((avp[x], bvp[f[x]]), (afp[x], bfp[f[x]]), (x ^ 1, f[x] ^ 1)):
                if xx in f:
                    if f[xx] != kk:
                        ok = False
                        break
                else:
                    f[xx] = kk
                    todo.append(xx)
        if ok and len(f) == len(AH) and len(set(f.values())) == len(AH):
            out.append(f)
    return out


def degenerate_maps():
    # maps having a quadrilateral two of whose sides are carried by the same
    # edge of the radial map. This happens exactly at a leaf edge, where
    # fp[h] == h ^ 1, and at a monogon face, where fp[h] == h; none of the maps
    # of sample_maps() has either.
    from combisurf import OrientedMap
    return [
        OrientedMap(vp="(0,1,~0,~1,2)(~2)"),       # a leaf edge
        OrientedMap(vp="(0,1,~0,2,~2,~1)"),        # a monogon face
        OrientedMap(vp="(0,1,~0,~1,2,3,~3)(~2)"),  # both
    ]


def quad_system_maps():
    from combisurf import OrientedMap
    # the last one has a deleted edge whose image is empty, so that a
    # contracted edge and a monogon face are not the only ways to get one
    return sample_maps() + degenerate_maps() + [
        OrientedMap("(0,~2,4,~1,~0,3)(1,~4)(2,~3)",
                    "(0,~1,~4,~2,~3,~0,3,2)(1,4)"),
    ]


def test_degenerate_maps_are_degenerate():
    # guards degenerate_maps() against silently losing what it is there for
    for m in degenerate_maps():
        fp = m.face_permutation(copy=False)
        assert m.is_connected() and m.genus() >= 1, m
        assert any(fp[h] == h or fp[h] == h ^ 1 for h in m.half_edges()), m


def test_quad_system_shape():
    # a spanning forest and coforest give a quadrangulation with two vertices
    # of degree 4g, 4g edges and 2g quadrilateral faces
    for m in quad_system_maps():
        if not m.is_connected():
            continue
        g = m.genus()
        if g < 1:
            continue
        q = m.quad_system()
        assert q.num_vertices() == 2, m
        assert q.num_edges() == 4 * g, m
        assert q.num_faces() == 2 * g, m
        assert q.vertex_profile() == [4 * g, 4 * g], m
        assert set(q.face_profile()) == {4}, m
        assert q.genus() == g, m


def test_quad_system_projection():
    for m in quad_system_maps():
        if not m.is_connected() or m.genus() < 1:
            continue
        fp = m.face_permutation(copy=False)
        forest, coforest, _ = m.forest_coforest_decomposition()
        contracted = {h // 2 for h in forest if h != -1}
        q, proj = m.quad_system(forest, coforest, mapping=True)

        for h in m.half_edges():
            p = proj[h]
            # the image is a walk of length two unless the folds identify its
            # two half-edges. That always happens for a contracted edge and
            # for a monogon face, and it happens for some deleted edges too,
            # so the converse does not hold.
            assert len(p) in (0, 2), (m, h)
            if h // 2 in contracted or fp[h] == h or fp[h ^ 1] == h ^ 1:
                assert len(p) == 0, (m, h)
            # the walk lives in the quad system
            assert all(x in list(q.half_edges()) for x in p), (m, h)
        # the two half-edges of an edge give reverse walks
        for h in m.half_edges():
            p, pp = proj[h], proj[h ^ 1]
            if len(p) == 2:
                assert list(pp) == [p[1] ^ 1, p[0] ^ 1], (m, h)


def test_quad_system_matches_QuadSystem():
    # fed the decomposition that QuadSystem uses, the two agree, projection
    # included
    from combisurf import QuadSystem
    from combisurf.quad_system import tree_co_tree # TODO: the function tree_co_tree no longer exists. We should change this test. 

    tested = 0
    for m in sample_maps():
        if not m.is_connected() or m.genus() < 2:
            continue
        # tree_co_tree does not support maps with inactive half-edges
        if list(m.half_edges()) != list(range(2 * m.num_edges())):
            continue
        code = tree_co_tree(m)
        forest = [2 * e for e in m.edge_indices() if code[e] == 0]
        coforest = [2 * e for e in m.edge_indices() if code[e] == 1]
        q, proj = m.quad_system(forest, coforest, mapping=True)
        Q = QuadSystem(m)

        # QuadSystem._proj is not orientation consistent: _proj[ep(h)] is not
        # the reverse of _proj[h]. The two agree on the even half-edges, which
        # already pins the quadrangulation and the projection.
        carried = [f for f in all_isomorphisms(q, Q._quad)
                   if all((not proj[h] and not Q._proj[h])
                          or [f[x] for x in proj[h]] == list(Q._proj[h])
                          for h in m.half_edges() if h % 2 == 0)]
        assert carried, m
        tested += 1
    assert tested


def test_quad_system_genus_zero():
    # in genus zero the forest and the coforest are spanning, since Euler
    # gives ne = (nv - 1) + (nf - 1) and leaves no complementary edge, so
    # everything collapses: the quad system is the empty map and every
    # half-edge projects to the empty walk
    from combisurf import OrientedMap

    maps = [m for m in quad_system_maps() if m.is_connected() and m.genus() == 0]
    maps += [OrientedMap(vp="(0,~0)"),
             OrientedMap(vp="(0,1,~1,~0)"),
             OrientedMap(vp="(0,1,2)(~0)(~1)(~2)")]
    assert maps
    for m in maps:
        forest, coforest, comp = m.forest_coforest_decomposition()
        assert not list(comp), m
        q, proj = m.quad_system(forest, coforest, mapping=True)
        assert q == OrientedMap("", ""), m
        assert q.num_edges() == 0, m
        assert all(p is None or len(p) == 0 for p in proj), m

    # fed a coforest that is not spanning, the same map gives a genuine
    # quadrangulation instead
    m = OrientedMap(vp="(0,~0)")
    forest, coforest, _ = m.forest_coforest_decomposition()
    q = m.quad_system(forest, [])
    assert q == m.radial_map(), m
    assert set(q.face_profile()) == {4}, m
    assert q.genus() == 0, m


def test_quad_system_arguments():
    from combisurf import OrientedMap

    m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
    forest, coforest, _ = m.forest_coforest_decomposition()
    with pytest.raises(ValueError, match="together"):
        m.quad_system(forest)
    with pytest.raises(ValueError, match="together"):
        m.quad_system(coforest=coforest)

    assert not m.quad_system().is_mutable()
    assert m.quad_system(mutable=True).is_mutable()

    h = next(x for x in forest if x != -1)
    with pytest.raises(ValueError, match="listed twice"):
        m.quad_system(list(forest) + [h], coforest)
    # an edge counts as listed whichever of its half-edges names it
    with pytest.raises(ValueError, match="listed twice"):
        m.quad_system(forest, list(coforest) + [h ^ 1])

    f = OrientedMap("(0,2,~2)")
    assert f.has_folded_edge()
    with pytest.raises(NotImplementedError):
        f.quad_system()


def test_quad_system_relabel():
    for m in quad_system_maps():
        if not m.is_connected() or m.genus() < 1:
            continue
        forest, coforest, _ = m.forest_coforest_decomposition()
        plain, proj = m.quad_system(forest, coforest, mapping=True)
        compact, proj2 = m.quad_system(forest, coforest, relabel=True, mapping=True)

        # no inactive half-edge left
        assert list(compact.half_edges()) == list(range(2 * compact.num_edges())), m

        # the two describe the same quadrangulation
        assert find_isomorphism(plain, compact) is not None, m

        # the two projections differ exactly by the compaction, which goes
        # edge by edge and keeps the parity inside each edge
        survivors = sorted({y // 2 for y in plain.half_edges()})
        relabelling = {}
        for i, e in enumerate(survivors):
            relabelling[2 * e] = 2 * i
            relabelling[2 * e + 1] = 2 * i + 1
        for h in m.half_edges():
            assert list(proj2[h]) == [relabelling[x] for x in proj[h]], (m, h)

        # the parity of the labels still gives the bipartition of the vertices
        h2v = compact.half_edge_to_vertex()
        assert len({h2v[y] for y in compact.half_edges() if y % 2 == 0}) == 1, m
        assert len({h2v[y] for y in compact.half_edges() if y % 2 == 1}) == 1, m

        # and the walks still reverse properly
        for h in m.half_edges():
            if proj2[h]:
                assert list(proj2[h ^ 1]) == [proj2[h][1] ^ 1, proj2[h][0] ^ 1], (m, h)



def test_origin_simplification():
    from combisurf import OrientedMap
    from combisurf import QuadSystem, Geodesic
    from array import array

    m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12, 14], [3, 11, 13, 7, 1, 9, 15]])
    forest = array('i', [-1, 1, 5])
    coforest = array('i', [-1])
    q = QuadSystem(m, forest=forest, coforest=coforest)

    #spur removal
    g0 = Geodesic(q, [8, 5, 2, 1, 4, 9])
    g0.origin_simplification()
    g1 = Geodesic(q, [2, 1])
    assert g0 == g1 

    # whole geodesic bracket with firsrturn = 1
    g2 = Geodesic(q, [4, 7, 12, 23])
    g2.origin_simplification()
    g3 = Geodesic(q, [20, 11])
    assert g2 == g3

    # whole geodesic bracket with firstturn = d-1
    g4 = Geodesic(q, [1, 16, 23, 2, 17, 22, 13, 6])
    g4.origin_simplification()
    g5 = Geodesic(q, [15, 6, 9, 14, 1, 10])
    assert g4 == g5

    # bracket starting at the origin
    g6 = Geodesic(q, [7, 2, 17, 0])
    g6.origin_simplification()
    g7 = Geodesic(q, [20, 17])
    assert g6 == g7
    g8 = Geodesic(q, [14, 1, 10, 3, 18, 21, 18, 11])
    g8.origin_simplification()
    g9 = Geodesic(q, [17, 22, 13, 18, 21, 18])
    assert g8 == g9
    g10 = Geodesic(q, [20, 11, 8, 1])
    g10.origin_simplification()
    g11 = Geodesic(q, [7, 12])
    assert g10 == g11
    g12 = Geodesic(q, [23, 12, 17, 10, 3, 18])
    g12.origin_simplification()
    g13 = Geodesic(q, [6, 17, 10, 3])
    assert g12 == g13

    # bracket ending at the origin
    g14 = Geodesic(q, [5, 18, 11, 14])
    g14.origin_simplification()
    g15 = Geodesic(q, [18, 17])
    assert g14 == g15
    g16 = Geodesic(q, [10, 7, 12, 19, 6, 9])
    g16.origin_simplification()
    g17 = Geodesic(q, [7, 12, 23, 2])
    assert g16 == g17
    g18 = Geodesic(q, [1, 16, 3, 6])
    g18.origin_simplification()
    g19 = Geodesic(q, [16, 21])
    assert g18 == g19
    g20 = Geodesic(q, [10, 19, 20, 19, 2, 11, 0, 15])
    g20.origin_simplification()
    g21 = Geodesic(q, [19, 20, 19, 12, 23, 16])
    assert g20 == g21

    # double bracket at the origin
    g22 = Geodesic(q, [9, 14, 5, 18, 3, 12])
    g22.origin_simplification()
    g23 = Geodesic(q, [17, 18])
    assert g22 == g23

    # bracket containing the origin
    g24 = Geodesic(q, [9, 14, 5, 10, 23, 4, 19, 6])
    g24.origin_simplification()
    g25 = Geodesic(q, [10, 23, 4, 23, 2, 17])
    assert g24 == g25
    g26 = Geodesic(q, [22, 9, 14, 1, 10, 17])
    g26.origin_simplification()
    g27 = Geodesic(q, [14, 1, 14, 1])
    assert g26 == g27

    # intricated brackets
    g28 = Geodesic(q, [15, 18, 1, 14, 5, 6, 9, 16, 11, 0, 17, 20])
    g28.origin_simplification()
    g29 = Geodesic(q, [6, 9])
    assert g28 == g29

def test_canonical():
    from combisurf import OrientedMap
    from combisurf import QuadSystem, Geodesic
    from array import array

    m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12, 14], [3, 11, 13, 7, 1, 9, 15]])
    forest = array('i', [-1, 1, 5])
    coforest = array('i', [-1])
    q = QuadSystem(m, forest=forest, coforest=coforest)

    # whole geodesic of turn 2
    g0 = Geodesic(q, [15, 6, 9, 14, 1, 10, 21, 8, 19, 2])
    g0.canonical()
    g0._check()
    g1 = Geodesic(q, [16, 23, 2, 17, 22, 13, 6, 5, 12, 1])
    assert g0 == g1

    # no change at a canonical path
    g2 = Geodesic(q, [6, 15, 10, 21])
    g2.canonical()
    g2._check()
    g3 = Geodesic(q, [6, 15, 10, 21])
    assert g2 == g3

    # whole geodesic L
    g4 = Geodesic(q, [14, 1, 10, 3, 22, 17, 0, 13])
    g4.canonical()
    g4._check()
    g5 = Geodesic(q, [10, 17, 22, 7, 14, 3, 18, 23])
    assert g4 == g5

    # whole geodesic L
    g6 = Geodesic(q, [9, 14, 1, 10, 3, 22, 17, 0])
    g6.canonical()
    g6._check()
    g7 = Geodesic(q, [23, 2, 17, 22, 7, 14, 3, 18])
    assert g6 == g7

    # whole geodesic L of length 2
    geo0 = Geodesic(q, [3, 12])
    geo0.canonical()
    geo0._check()
    geo1 = Geodesic(q, [11, 8])
    assert geo0 == geo1
    geo2 = Geodesic(q, [12, 3])
    geo2.canonical()
    geo2._check()
    geo3 = Geodesic(q, [8, 11])
    assert geo2 == geo3

    # whole geodesic L
    geo4 = Geodesic(q, [12, 23, 0, 7])
    geo4.canonical()
    geo4._check()
    geo5 = Geodesic(q, [0, 5, 20, 11])
    assert geo4 == geo5
    geo6 = Geodesic(q, [9, 10, 15, 6])
    geo6.canonical()
    geo6._check()
    geo7 = Geodesic(q, [23, 6, 1, 16])
    assert geo6 == geo7

    # general L
    g8 = Geodesic(q, [20, 19, 6, 11])
    g8.canonical()
    g8._check()
    g9 = Geodesic(q, [20, 23, 12, 11])
    assert g8 == g9

    # general L
    g10 = Geodesic(q, [22, 11, 14, 1, 10, 7])
    g10.canonical()
    g10._check()
    g11 = Geodesic(q, [22, 17, 22, 13, 2, 7])
    assert g10 == g11

    # general L
    g12 = Geodesic(q, [21, 22, 13, 6, 13, 10])
    g12.canonical()
    g12._check()
    g13 = Geodesic(q, [21, 22, 13, 18, 23, 10])
    assert g12 == g13

    # general L
    g14 = Geodesic(q, [2, 7, 12, 23, 16, 11, 8, 17])
    g14.canonical()
    g14._check()
    g15 = Geodesic(q, [2, 1, 20, 11, 0, 15, 8, 17])
    assert g14 == g15

    # general L
    g16 = Geodesic(q, [18, 9, 0, 13, 4, 7, 2, 15, 6, 9, 14, 11, 4, 3])
    g16.canonical()
    g16._check()
    g17 = Geodesic(q, [18, 9, 20, 3, 18, 9, 16, 23, 2, 17, 4, 11, 4, 3])
    assert g16 == g17


def test_star_shaped_space():
    from combisurf import OrientedMap
    from combisurf import QuadSystem, StarShapedSpace
    
    m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
    q = QuadSystem(m)
    s0 = StarShapedSpace(q, 0)
    s1 = StarShapedSpace(q, 1)

    assert s0._vertices == [0]
    assert s0._quadsystem == s1._quadsystem == q
    assert s1._vertices == [1]

    assert s0.insert_edge(0, 8) == 1
    assert s0.insert_edge(0, 6) == 2
    assert s0.insert_edge(1, 7) == 3

    assert s0.contains_edge(1, 7)
    assert s0.contains_edge(1, 9)
    assert not s0.contains_edge(1, 11)
    assert not s0.contains_edge(3, 8)
    with pytest.raises(ValueError, match="There is no vertex 4 in the StarShapedSpace."):
        s0.contains_edge(4, 3)

    assert s0.insert_edge(1, 13) == 4
    assert s0._vertices == [0, 1, 1, 0, 0, 1]
    assert s0._inedges[0] == {8: 1, 6: 2, 10: 5}
    assert s0._outedges[4] == [(4, 5), (12, 1)]

    assert s1.insert_edge(0, 1) == 1
    assert s1.insert_edge(1, 10) == 2
    assert s1.insert_edge(2, 1) == 3
    assert s1.insert_edge(3, 8) == 4
    assert s1.insert_edge(0, 7) == 8
    assert s1.insert_edge(0, 5) == 7
    assert s1._vertices == [1, 0, 1, 0, 1, 0, 1, 0, 0]
    assert s1._inedges[0] == {1: 1, 5: 7, 7: 8}
    assert s1._outedges[0] == []
    assert s1._outedges[4] == [(3, 5), (9, 3)]
    assert s1._inedges[4] == {}
    

    