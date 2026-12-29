"""Enumerate connected 2->3/4 trees along the unique path between beams."""
import re
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product


def partons(flavours):
    if flavours not in (4,5):
        raise ValueError('Use four or five proton flavours')
    quarks=('u','d','s','c','b')[:flavours]
    return {'g',*quarks,*(x+'~' for x in quarks)}


def incoming_pairs(flavours, initial):
    """Legacy proton-only helper."""
    beam = partons(flavours)
    if initial is None:
        return list(combinations_with_replacement(sorted(beam), 2))
    if len(initial) != 2 or not set(initial) <= beam:
        raise ValueError('Expected two partons from '+', '.join(sorted(beam)))
    return [tuple(sorted(initial))]


def beam_selection(t, flavours, initial=None, beam_a=None, beam_b=None):
    """Expand two independent physical beam pools into unordered incoming pairs."""
    proton = partons(flavours)
    if initial is not None:
        if beam_a is not None or beam_b is not None:
            raise ValueError('Choose --initial or two beam pools')
        if isinstance(initial, str) or len(initial) != 2:
            raise ValueError('Expected exactly two initial particles')
        beam_a, beam_b = [initial[0]], [initial[1]]
    elif beam_a is None and beam_b is None:
        return sorted(proton), sorted(proton), incoming_pairs(flavours, None)
    elif beam_a is None or beam_b is None:
        raise ValueError('Specify both --beam-a and --beam-b')

    def expand(pool):
        names = set()
        for x in ([pool] if isinstance(pool, str) else pool):
            if x == '@p' and initial is None:
                names.update(proton)
            elif x not in t.anti:
                raise ValueError(f'Unknown incoming particle {x}. Use physical component names')
            elif flavours == 4 and x in ('b', 'b~'):
                raise ValueError('Use --flavours 5 for incoming bottom')
            else:
                names.add(x)
        if not names:
            raise ValueError('Empty beam pool')
        return sorted(names)

    left, right = expand(beam_a), expand(beam_b)
    pairs = sorted({tuple(sorted(pair)) for pair in product(left, right)})
    return left, right, pairs


def tags(t,initial,primary,path):
    """Descriptive graph features, without assigning gauge-invariant subsets."""
    found=set()
    if any(x not in t.sm for x in primary) and any(x in t.sm for x in primary):
        found.add('associated')
    if len(path)>1:
        ends=[(initial[0],path[0][0],path[0][1]),
              (initial[1],t.anti[path[-2][0]],path[-1][1])]
        for beam,line,branches in ends:
            if beam==line and branches in (('g',),('a',)):
                found.add('ISR')
        if len(path)>=3 and all(beam!='g' and line in ('W+','W-','Z','a')
                and len(branches)==1 and branches[0] in QUARKS
                for beam,line,branches in ends):
            found.add('VBF')
    if any(final_radiation(branch) for _,roots in path for branch in roots):
        found.add('FSR')
    return sorted(found)


@lru_cache(16384)
def final_radiation(branch):
    """Match a terminal p -> p g or p -> p photon split at any depth."""
    for p,a,b in re.findall(r'(?:^|[(,])([^(),]+)\(([^(),]+),([^(),]+)\)',branch):
        if (p==a and b in ('g','a')) or (p==b and a in ('g','a')):
            return True
    return False


QUARKS={p+s for p in ('u','d','c','s','b','t') for s in ('','~')}


def direct(t,pairs,maximum,keep_sm):
    """Yield one incoming pair and multiplicity at a time.

    A beam-path step emits one or two unordered time-like subtrees and
    continues along a labelled propagator. All momenta remain symbolic.
    """
    splits=defaultdict(set)
    steps=defaultdict(set)
    for vertex in t.vertices:
        for i,p in enumerate(vertex):
            rest=vertex[:i]+vertex[i+1:]
            splits[t.anti[p]].add(rest)
            for j,q in enumerate(rest):
                steps[t.anti[p]].add((q,rest[:j]+rest[j+1:]))

    @lru_cache(None)
    def forests(roots,n):
        if len(roots)>n:
            return ()
        if len(roots)>1:
            result=set()
            for k in range(1,n-len(roots)+2):
                for left,right in product(forests(roots[:1],k),forests(roots[1:],n-k)):
                    result.add((tuple(sorted(left[0]+right[0])),tuple(sorted(left[1]+right[1])),
                                left[2] or right[2]))
            return tuple(result)
        p,=roots
        new=p not in t.sm
        if n==1:
            return (((p,),(p,),new),)
        return tuple((leaves,(p+'('+','.join(children)+')',),new or bsm)
                     for split in splits[p] for leaves,children,bsm in forests(split,n))

    @lru_cache(None)
    def transitions(a,b,n):
        choices=[]
        for q,roots in steps[a]:
            for k in range(len(roots),n+1):
                if k==n and q!=t.anti[b]:
                    continue
                if k<n and not transitions(q,b,n-k):
                    continue
                branches=forests(roots,k)
                if branches:
                    choices.append((q,n-k,branches))
        return choices

    def walk(a,b,n,leaves,path,bsm):
        for q,remaining,choices in transitions(a,b,n):
            new=bsm or q not in t.sm
            for final,roots,extra in choices:
                if remaining:
                    yield from walk(q,b,remaining,leaves+final,path+((q,roots),),new or extra)
                else:
                    yield tuple(sorted(leaves+final)),path+(('',roots),),new or extra

    def reverse(path):
        return tuple((t.anti[path[i-1][0]] if i else '',path[i][1])
                     for i in reversed(range(len(path))))

    for n in range(3,maximum+1):
        for a,b in pairs:
            paths=defaultdict(set)
            for final,path,bsm in walk(a,b,n,(),(),a not in t.sm or b not in t.sm):
                # Keep SM alternatives for final states with virtual new exchange.
                if a==b and path>reverse(path):
                    continue
                paths[final].add((path,bsm))
            for final,trees in sorted(paths.items()):
                flags={new for _,new in trees}
                if True not in flags and not keep_sm(final):
                    continue
                yield (a,b),final,trees,flags
    transitions.cache_clear()
    forests.cache_clear()
