"""Structural vertex-factor products. No coefficients, amplitudes or rates."""
from collections import Counter, defaultdict
from .mechanisms import production_paths

UNIT = frozenset({((), ())})


def minimal(sets):
    """Inclusion-minimal supports. Distinct from minimum cardinality."""
    result, smaller = [], []
    last_size = -1
    for names in sorted(set(sets), key=lambda s: (len(s), sorted(s))):
        if len(names) != last_size:
            last_size = len(names)
            smaller = list(result)
        if not any(prev <= names for prev in smaller):
            result.append(names)
    return [sorted(s) for s in result]


def support(term):
    return frozenset(x.rstrip('*') for x in term[0] if x != 'vev')


def render(term):
    factors, masses = term
    return dict(powers=dict(Counter(x for x in factors if not x.endswith('*'))),
                conjugate_powers=dict(Counter(x[:-1] for x in factors if x.endswith('*'))),
                masses=list(masses))


class Dependencies:
    def __init__(self, t, limit):
        self.t, self.limit = t, limit
        self.labels = defaultdict(set)
        self.count = 0
        self.vertices = {}

    def check(self, size):
        if size > self.limit:
            raise ValueError('Dependency limit exceeded. Narrow the initial or primary state, depth or decay budget')

    def multiply(self, left, right):
        if left == UNIT:
            return right
        if right == UNIT:
            return left
        out = set()
        for a, ma in left:
            for b, mb in right:
                out.add((tuple(sorted(a+b)), tuple(sorted(set(ma).union(mb)))))
                self.check(len(out))
        return frozenset(out)

    def vertex(self, legs):
        from .collider import MASSLESS
        key = tuple(sorted(legs))
        if key not in self.vertices:
            factors = self.t.factors.get(key)
            if not factors:
                raise ValueError(f'No symbolic coupling labels for vertex {key}')
            masses = tuple(sorted({self.t.mass_key[x] for x in legs if self.t.base[x] not in MASSLESS}))
            self.vertices[key] = frozenset((f, masses) for f in factors)
        return self.vertices[key]

    def product(self, vertices):
        terms = UNIT
        for legs in vertices:
            terms = self.multiply(terms, self.vertex(legs))
        return terms

    def production(self, incoming, primary, paths):
        record = dict(initial=incoming, primary=primary)
        if len(primary) <= 2:
            record['paths'] = paths
        else:
            record['trees'] = [dict(steps=path) for path, _ in paths]
        terms = set()
        for _, _, vertices in production_paths(self.t, record):
            terms.update(self.product(vertices))
            self.check(len(terms))
        return frozenset(terms)

    def decay(self, decay, trees):
        def walk(node):
            p, children = node
            if children:
                yield (self.t.anti[p], *(x for x, _ in children))
                for child in children:
                    yield from walk(child)

        if not trees:
            return self.vertex((self.t.anti[decay[0]], *decay[1:]))
        out = set()
        for tree in trees:
            out.update(self.product(walk(tree)))
            self.check(len(out))
        return frozenset(out)

    def collect(self, label, prod, decay):
        terms = self.labels[label]
        before = len(terms)
        terms.update(self.multiply(prod, decay))
        self.count += len(terms)-before
        self.check(self.count)

    def full(self, result):
        """Keep separate products on each production and decay alternative."""
        vertices = result['vertex_index']
        for v in vertices:
            v['factors'] = [render(term) for term in sorted(self.vertex(v['legs']))]

        def alternatives(routes):
            terms = set()
            for route in routes:
                group = self.product(vertices[i]['legs'] for i in route['vertices'])
                route['dependencies'] = [render(term) for term in sorted(group)]
                terms.update(group)
                self.check(len(terms))
            return frozenset(terms)

        decays = []
        for h in result['histories']:
            terms = UNIT
            for step in h['mechanisms']:
                terms = self.multiply(terms, alternatives(step['alternatives']))
            decays.append(terms)
        for record in result['production']:
            prod = alternatives(record['mechanisms'])
            for i in record['histories']:
                self.collect(result['histories'][i]['inclusive'], prod, decays[i])

    def sources(self):
        names = {f.rstrip('*') for terms in self.labels.values() for factors, _ in terms for f in factors}
        known = getattr(self.t, 'factor_sources', {})
        return {name: known.get(name, dict(kind='physical_label')) for name in sorted(names)}

    def summary(self):
        return {key: dict(alternatives=[render(term) for term in sorted(terms)],
                          minimal_coupling_sets=minimal(map(support, terms)))
                for key, terms in sorted(self.labels.items())}
