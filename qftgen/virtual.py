"""Rooted decay trees with explicit internal lines, independent of production."""
from collections import defaultdict
from functools import lru_cache


def conjugates(t, names):
    if isinstance(names, str):
        names = [names]
    result = set()
    for name in names:
        if name not in t.anti:
            raise ValueError(f'Unknown particle {name}')
        result.update((name, t.anti[name]))
    return result


def decay_trees(t, parent, via=None, *, max_final=5, limit=200000, max_virtual=3):
    """Map sorted final tuples to virtual trees (particle, tuple of children).

    Each result has at least one internal line. A leaf has no children.
    Omit via for automatic non-SM exchange. The root costs no propagator.
    Only the external threshold is tested. A propagator may also resonate.
    """
    from .collider import consistent, MASSLESS

    if not 3 <= max_final <= 5 or limit < 1:
        raise ValueError('Require max_final 3..5 and a positive limit')
    if parent not in t.anti:
        raise ValueError(f'Unknown parent {parent}')
    if not 1 <= max_virtual <= 3:
        raise ValueError('Require max_virtual 1..3')
    allowed = set(t.anti)-t.sm if via is None else conjugates(t, via)
    if via is None and not allowed:
        return {}
    if not allowed:
        raise ValueError('Specify at least one virtual mediator')
    if parent in t.stable or t.base[parent] in MASSLESS:
        return {}
    splits = defaultdict(set)
    for vertex in t.vertices:
        for i, x in enumerate(vertex):
            # All vertex legs point outwards.
            splits[t.anti[x]].add(vertex[:i] + vertex[i+1:])

    def forest(roots, n, budget):
        if not roots:
            if n == 0:
                yield (), (), 0
            return
        first, *rest = roots
        for size in range(1, n - len(rest) + 1):
            if size > 1 and (first not in allowed or budget == 0):
                break
            for leaves, branch, used in grow(first, size, budget):
                for others, siblings, more in forest(rest, n-size, budget-used):
                    yield tuple(sorted(leaves + others)), tuple(sorted((branch,) + siblings)), used+more

    @lru_cache(None)
    def grow(p, n, budget):
        if n == 1:
            if t.mass_key[p] == t.mass_key[parent]:
                return ()
            return (((p,), (p, ()), 0),)
        trees = set()
        for roots in splits[p]:
            for leaves, children, used in forest(roots, n, budget-1):
                trees.add((leaves, (p, children), used+1))
                if len(trees) > limit:
                    raise ValueError('Virtual tree limit exceeded')
        return tuple(sorted(trees))

    result = defaultdict(list)
    count = 0
    for n in range(3, max_final+1):
        for leaves, tree, _ in grow(parent, n, max_virtual+1):
            if not any(children for _, children in tree[1]):
                continue
            if not consistent(t, [(parent, *leaves)]):
                continue
            count += 1
            if count > limit:
                raise ValueError('Virtual tree limit exceeded')
            result[leaves].append(tree)
    return dict(result)


def internal(tree):
    for p, children in tree[1]:
        if children:
            yield p
            yield from internal((p, children))


def describe(t, tree):
    """All-outgoing vertices and available parameter support for one tree."""
    vertices = []

    def walk(node):
        p, children = node
        if children:
            legs = tuple(sorted([t.anti[p], *(x for x, _ in children)]))
            vertices.append(dict(legs=legs, parameters=sorted(t.parameters.get(legs, ()))))
            for child in children:
                walk(child)

    walk(tree)
    return dict(mediators=list(internal(tree)), vertices=vertices,
                vertex_count=len(vertices), propagator_count=len(vertices)-1)
