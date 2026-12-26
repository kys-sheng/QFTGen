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


def decay_trees(t, parent, via, *, max_final=5, limit=200000):
    """Map sorted final tuples to virtual trees (particle, tuple of children).

    Each result has at least one internal line. A leaf has no children.
    Only the external threshold is tested. A propagator may also resonate.
    """
    from .collider import consistent, MASSLESS

    if not 3 <= max_final <= 5 or limit < 1:
        raise ValueError('Require max_final 3..5 and a positive limit')
    if parent not in t.anti:
        raise ValueError(f'Unknown parent {parent}')
    allowed = conjugates(t, via)
    if not allowed:
        raise ValueError('Specify at least one virtual mediator')
    if parent in t.stable or t.base[parent] in MASSLESS:
        return {}
    splits = defaultdict(set)
    for vertex in t.vertices:
        for i, x in enumerate(vertex):
            # All vertex legs point outwards.
            splits[t.anti[x]].add(vertex[:i] + vertex[i+1:])

    def forest(roots, n):
        if not roots:
            if n == 0:
                yield (), ()
            return
        first, *rest = roots
        for size in range(1, n - len(rest) + 1):
            if size > 1 and first not in allowed:
                break
            for leaves, branch in grow(first, size):
                for others, siblings in forest(rest, n-size):
                    yield tuple(sorted(leaves + others)), tuple(sorted((branch,) + siblings))

    @lru_cache(None)
    def grow(p, n):
        if n == 1:
            return (((p,), (p, ())),)
        trees = set()
        for roots in splits[p]:
            for leaves, children in forest(roots, n):
                trees.add((leaves, (p, children)))
                if len(trees) > limit:
                    raise ValueError('Virtual tree limit exceeded')
        return tuple(sorted(trees))

    result = defaultdict(list)
    count = 0
    for n in range(3, max_final+1):
        for leaves, tree in grow(parent, n):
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
