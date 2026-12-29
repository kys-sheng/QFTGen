"""Inclusive signature search without materializing the history Cartesian product."""
from collections import Counter
from functools import lru_cache

from .virtual import internal
from .dependencies import UNIT


def mass_relations(t, order, active):
    """Represent strict mass constraints by the transitive closure of their edges."""
    # The on-shell and virtual decay tables already check single-decay vetoes.
    fixed = frozenset(zip(order[1:], order))

    @lru_cache(32768)
    def close(edges):
        children = {}
        for a, b in edges | fixed:
            children.setdefault(a, set()).add(b)
        for pivot, lower in children.items():
            for upper in children.values():
                if pivot in upper:
                    upper.update(lower)
        if any(a in lower for a, lower in children.items()):
            return None
        # Only a possible parent can acquire new outgoing constraints.
        # Keep paths through the fixed SM order before removing sinks.
        return frozenset((a, b) for a, lower in children.items() if a in active
                         for b in lower if b in active)

    base = close(frozenset())

    @lru_cache(32768)
    def join(a, b):
        if a == b or b == base:
            return a
        if a == base:
            return b
        return close(a | b)

    def edges(p, roots):
        return close(frozenset((t.mass_key[p], t.mass_key[x]) for x in roots))

    return base, join, edges


def compress(t, order, parents, choices, virtual, has_bsm, signature, depth, max_decay, max_final, limit, deps=None):
    """Return a consumer for one production state and the accumulated summary.

    A key keeps one inclusive token per external particle, including one
    empty token per invisible particle. A value stores independent aggregates:
    minimum vertex count and union of possible virtual mediator labels.
    """
    base, join, edges = mass_relations(t, order, {t.mass_key[p] for p in parents})
    empty = frozenset()
    origins = {'direct': set(), 'cascade': set()}
    minimum, used, virtual_labels = {}, set(), set()
    peaks = [0]

    def put(out, key, cost, via, terms):
        old = out.get(key)
        if old is not None:
            cost, via = min(cost, old[0]), via | old[1]
            if deps:
                terms = terms | old[2]
                deps.check(len(terms))
        out[key] = cost, via, terms
        if len(out) > limit:
            raise ValueError('Compressed branch limit exceeded')
        peaks[0] = max(peaks[0], len(out))

    def combine(roots, d, budget, start, cap, *, production=False):
        states = start
        for index, p in enumerate(roots):
            following = {}
            available = budget - (len(roots)-index-1)
            for (tokens, constraints, bsm, decayed), (cost, via, before) in states.items():
                room = min(cap, available-len(tokens))
                if room < 1:
                    continue
                for (other, graph, new, split), (extra, mediators, after) in expand(p, d, room).items():
                    merged = join(constraints, graph)
                    if merged is None:
                        continue
                    if production and index == len(roots)-1:
                        # All primary legs are compatible. No later comparison
                        # can depend on their particular mass ordering.
                        merged = base
                    key = (tuple(sorted(tokens+other)), merged, bsm or new, decayed or split)
                    put(following, key, cost+extra, via | mediators,
                        deps.multiply(before, after) if deps else UNIT)
            states = following
        return states

    @lru_cache(None)
    def expand(p, d, budget):
        token = '' if p in t.invisible else signature(t, (p,))['inclusive']
        out = {((token,), base, False, False): (0, empty, UNIT)}
        if d and budget >= 2:
            for roots in choices(p):
                if len(roots) > budget:
                    continue
                decay = (p, *roots)
                trees = virtual.get(decay, ())
                lines = [tuple(internal(tree)) for tree in trees]
                cost = 1 + min(map(len, lines), default=0)
                via = frozenset(x for path in lines for x in path)
                graph = edges(p, roots)
                if graph is None:
                    continue
                seed = {((), graph, has_bsm(decay), True): (cost, via, deps.decay(decay, trees) if deps else UNIT)}
                for key, (steps, used_here, terms) in combine(roots, d-1, budget, seed, budget).items():
                    put(out, key, steps, used_here, terms)
        return out

    @lru_cache(None)
    def consume(primary, require_bsm):
        seed = {((), base, False, False): (0, empty, UNIT)}
        retained = False
        groups = {}
        for (tokens, _, bsm, decayed), (cost, via, terms) in combine(
                primary, depth, max_final, seed, max_decay, production=True).items():
            if require_bsm and not bsm:
                continue
            retained = True
            counts = Counter(tokens)
            met = counts.pop('', 0)
            parts = [(str(n) if n > 1 else '') + x for x, n in sorted(counts.items())]
            label = ' + '.join(parts + (['MET'] if met else []))
            if deps:
                groups.setdefault(label, set()).update(terms)
                deps.check(len(groups[label]))
            origins['cascade' if decayed else 'direct'].add(label)
            minimum[label] = min(cost, minimum.get(label, cost))
            if via:
                used.update(via)
                virtual_labels.add(label)
            if len(minimum) > limit:
                raise ValueError('Compressed signature limit exceeded')
        return retained, groups

    def summary():
        return dict(compressed=True, history_count=None, signature_count=len(minimum),
                    peak_branch_states=peaks[0], signatures=sorted(minimum),
                    by_origin={key: sorted(values) for key, values in origins.items()},
                    min_decay_vertices=dict(sorted(minimum.items())),
                    virtual_signatures=sorted(virtual_labels), used_mediators=sorted(used))

    return consume, summary
