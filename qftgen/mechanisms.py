"""Optional per-signature links to physical vertex and component records."""
from collections import defaultdict
import re


def branch(text):
    """Read one labelled subtree from multibody.direct's branch notation."""
    tokens = iter(re.findall(r'[^(),]+|[(),]', text))

    def parse():
        name = next(tokens)
        end = next(tokens, None)
        children = []
        if end == '(':
            while True:
                child, end = parse()
                children.append(child)
                if end == ')':
                    break
                if end != ',':
                    raise ValueError(f'Invalid subtree {text}')
            end = next(tokens, None)
        return (name, children), end

    node, end = parse()
    if end is not None:
        raise ValueError(f'Invalid subtree {text}')
    return node


def production_paths(t, record):
    """Recover all-outgoing vertex legs, including the sign of each exchanged line."""
    a, b = (t.anti[x] for x in record['initial'])
    final = record['primary']
    for kind, line in record.get('paths', ()):
        if not line:
            vertices = [(a, b, *final)]
        elif kind == 's':
            vertices = [(a, b, line), (t.anti[line], *final)]
        else:
            x, y = final if kind == 't' else reversed(final)
            vertices = [(a, x, line), (b, y, t.anti[line])]
        yield kind, [line] if line else [], vertices
    for tree in record.get('trees', ()):
        lines, vertices = [], []

        def visit(node):
            p, children = node
            if children:
                lines.append(p)
                vertices.append((t.anti[p], *(x for x, _ in children)))
                for child in children:
                    visit(child)

        left = a
        for line, roots in tree['steps']:
            nodes = [branch(root) for root in roots]
            vertices.append((left, line or b, *(p for p, _ in nodes)))
            for node in nodes:
                visit(node)
            if line:
                lines.append(line)
                left = t.anti[line]
        yield 'tree', lines, vertices


def index(t, result):
    """Keep alternative production paths and decay diagrams factored by history."""
    vertices, links = {}, defaultdict(list)

    def vertex(legs):
        key = tuple(sorted(legs))
        if key not in t.vertices:
            raise ValueError(f'Unknown reconstructed vertex {key}')
        if key not in vertices:
            vertices[key] = dict(id=len(vertices), legs=key, parameters=sorted(t.parameters.get(key, ())))
        return vertices[key]['id']

    def bsm(names):
        return sorted(set(names)-t.sm)

    for i, record in enumerate(result['production']):
        record['mechanisms'] = [
            dict(topology=kind, mediators=lines, bsm_mediators=bsm(lines),
                 vertices=[vertex(v) for v in legs])
            for kind, lines, legs in production_paths(t, record)]
        record['bsm_incoming'] = bsm(record['initial'])
        record['bsm_produced'] = bsm(record['primary'])
        for j in record['histories']:
            links[result['histories'][j]['inclusive']].append((i, j))

    for history in result['histories']:
        multi = {x['decay']: x['diagrams'] for x in history.get('virtual_trees', ())}
        steps = []
        for decay in history['decays']:
            p, *daughters = decay
            if decay in multi:
                alternatives = [
                    dict(bsm_mediators=bsm(diagram['mediators']),
                         vertices=[vertex(v['legs']) for v in diagram['vertices']])
                    for diagram in multi[decay]]
            else:
                alternatives = [dict(bsm_mediators=[], vertices=[vertex((t.anti[p], *daughters))])]
            steps.append(dict(parent=p, daughters=daughters, alternatives=alternatives))
        history['mechanisms'] = steps
        history['bsm_decaying'] = bsm(s['parent'] for s in steps)
        history['bsm_final'] = bsm(history['particles'])
        history['bsm_invisible'] = bsm(history['invisible'])
        history['bsm_stable'] = sorted(set(history['bsm_final']) & t.stable)

    vertex_index = list(vertices.values())
    signatures = {}
    for label, paths in sorted(links.items()):
        ids, particles = set(), set()
        for i in {i for i, _ in paths}:
            r = result['production'][i]
            particles.update(r['bsm_incoming'] + r['bsm_produced'])
            for route in r['mechanisms']:
                ids.update(route['vertices'])
                particles.update(route['bsm_mediators'])
        for j in {j for _, j in paths}:
            h = result['histories'][j]
            particles.update(h['bsm_decaying'] + h['bsm_final'])
            for step in h['mechanisms']:
                for route in step['alternatives']:
                    ids.update(route['vertices'])
                    particles.update(route['bsm_mediators'])
        signatures[label] = dict(
            links=paths, bsm_components=sorted(particles),
            bsm_fields=sorted({t.components.get(x, {}).get('field', t.base[x]) for x in particles}),
            parameter_union=sorted({p for k in ids for p in vertex_index[k]['parameters']}),
            unlabelled_vertices=sorted(k for k in ids if not vertex_index[k]['parameters']))
    return dict(vertex_index=vertex_index, signature_index=signatures)
