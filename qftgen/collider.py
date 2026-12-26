"""Structural pp signatures from physical vertices. All vertex legs point out."""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction
from .cache import digest
from .virtual import conjugates, decay_trees, internal
from .multibody import direct, incoming_pairs, partons, tags

UP = ('u','c','t')
DOWN = ('d','s','b')
LEPTONS = ('e','mu','tau')
NU = ('ve','vmu','vtau')
# Strict ordering only. No numerical masses or thresholds enter the catalogue.
ORDER = ('e-','u','d','s','mu-','c','tau-','b','W+','Z','h','t')
MASSLESS = {'g','a',*NU}


class Theory:
    def __init__(self):
        self.anti,self.base,self.charge = {},{},{}
        self.components,self.mass_key = {},{}
        self.vertices = set()
        self.sm = set()
        self.invisible = set()
        self.stable = set()

    def particle(self,p,anti,q):
        if p in self.anti or anti in self.anti or (p==anti and q):
            raise ValueError(f'Invalid or repeated physical particle {p}')
        self.anti.update({p:anti,anti:p})
        self.base.update({p:p,anti:p})
        self.mass_key.update({p:p,anti:p})
        self.charge.update({p:Fraction(q),anti:-Fraction(q)})

    def add(self,*legs):
        if len(legs) not in (3,4) or sum(self.charge[x] for x in legs):
            raise ValueError(f'Invalid vertex or electric charge mismatch {legs}')
        self.vertices.add(tuple(sorted(legs)))
        self.vertices.add(tuple(sorted(self.anti[x] for x in legs)))

    def configure(self,invisible=(),stable=()):
        for names,target in [(invisible,self.invisible),(stable,self.stable)]:
            if not isinstance(names,(list,tuple)):
                raise ValueError('Expected a particle list')
            for x in names:
                if x not in self.anti or x in self.sm:
                    raise ValueError(f'Expected a BSM particle, got {x}')
                if target is self.invisible and self.charge[x]:
                    raise ValueError('An invisible particle must be electrically neutral')
                target.update((x,self.anti[x]))
        self.stable.update(self.invisible)


def standard_model():
    """Tree-level physical SM, generic nonzero quark mixing, diagonal charged leptons."""
    t=Theory()
    for x in ('g','a','Z','h'):
        t.particle(x,x,0)
    t.particle('W+','W-',1)
    for x in UP+DOWN:
        t.particle(x,x+'~',Fraction(2 if x in UP else -1,3))
    for l,n in zip(LEPTONS,NU):
        t.particle(l+'-',l+'+',-1)
        t.particle(n,n+'~',0)
        t.invisible.update([n,n+'~'])
        t.add('W+',l+'-',n+'~')
        t.add('Z',n,n+'~')
    for x in UP+DOWN+tuple(l+'-' for l in LEPTONS):
        for v in ('a','Z','h'):
            t.add(v,x,t.anti[x])
        if x in UP+DOWN:
            t.add('g',x,x+'~')
    for u,d in product(UP,DOWN):
        t.add('W+',u+'~',d)
    for x in ('g','h'):
        t.add(x,x,x)
        t.add(x,x,x,x)
    for x,y in [('W+','W-'),('Z','Z')]:
        t.add(x,y,'h')
        t.add(x,y,'h','h')
    for v in ('a','Z'):
        t.add('W+','W-',v)
        for w in ('a','Z'):
            t.add('W+','W-',v,w)
    t.add('W+','W-','W+','W-')
    t.sm=set(t.anti)
    return t


def production(t,flavours):
    """Index cubic currents by their open leg and enumerate both exchange cuts."""
    beam=partons(flavours)
    channels=defaultdict(set)
    ends=defaultdict(set)
    def emit(initial,final,topology,mediator=''):
        if all(x in beam for x in initial):
            key=(tuple(sorted(t.anti[x] for x in initial)),tuple(sorted(final)))
            channels[key].add((topology,mediator))
    for vertex in t.vertices:
        for i,j in combinations(range(len(vertex)),2):
            rest=tuple(x for k,x in enumerate(vertex) if k not in (i,j))
            if len(rest)>1 or t.base[rest[0]] not in MASSLESS:
                emit((vertex[i],vertex[j]),rest,'contact' if len(rest)==2 else 'resonance')
            if len(rest)==1:
                ends[rest[0]].add((vertex[i],vertex[j]))
    for h,left in ends.items():
        for a,b in product(left,ends.get(t.anti[h],())):
            emit(a,b,'s',h)
            # Anchor the exchanged line to the first canonical incoming particle.
            for i,j in product(range(2),repeat=2):
                incoming=(t.anti[a[i]],t.anti[b[j]])
                outgoing=(a[1-i],b[1-j])
                if incoming[0]>incoming[1]:
                    continue
                emit((a[i],b[j]),outgoing,'t' if outgoing[0]<=outgoing[1] else 'u',h)
                if outgoing[0]==outgoing[1]:
                    emit((a[i],b[j]),outgoing,'u',h)
    return channels


def consistent(t,decays):
    """Strict mass inequalities admit a positive hierarchical solution iff acyclic."""
    children=defaultdict(set)
    for high,low in zip(ORDER[1:],ORDER):
        children[high].add(low)
    for p,*daughters in decays:
        if t.base[p] in ('h','Z') and sum(t.base[x] in ('W+','Z') for x in daughters)>=2:
            return False
        children[t.mass_key[p]].update(t.mass_key[x] for x in daughters)
    done,active=set(),set()
    def visit(x):
        if x in active:
            return False
        if x in done:
            return True
        active.add(x)
        if not all(visit(y) for y in children.get(x,())):
            return False
        active.remove(x)
        done.add(x)
        return True
    return all(visit(x) for x in children)


def decay_table(t):
    table=defaultdict(set)
    for v in t.vertices:
        if len(v)!=3:
            continue
        for i,x in enumerate(v):
            p=t.anti[x]
            if p in t.stable or t.base[p] in MASSLESS:
                continue
            if p in t.sm and t.base[p] not in ('W+','Z','h','t'):
                continue
            a,b=v[:i]+v[i+1:]
            if consistent(t,[(p,a,b)]):
                table[p].add((a,b))
    return {p:sorted(v) for p,v in table.items()}


def signature(t,final):
    visible=[]
    invisible=[]
    for p in final:
        x=t.base[p]
        if p in t.invisible:
            invisible.append(p)
        elif x in ('u','d','s','c'):
            visible.append('j')
        elif p=='g':
            visible.append('j')
        elif x=='b':
            visible.append('b')
        elif p=='a':
            visible.append('gamma')
        else:
            visible.append(p)
    def pack(items):
        counts=Counter(items)
        return ' + '.join([(str(n) if n>1 else '')+x for x,n in sorted(counts.items())]
                          +(['MET'] if invisible else []))
    inclusive=['l'+x[-1] if x in ('e+','e-','mu+','mu-') else x for x in visible]
    return dict(particles=list(final),invisible=invisible,flavour=pack(visible),
                inclusive=pack(inclusive),invisible_only=not visible)


def catalogue(t,*,flavours=5,depth=2,max_final=5,include_sm=False,limit=200000,
              max_production=2,initial=None,summary=False,virtual_parents=(),via=()):
    if max_production not in (2,3,4) or max_production>max_final:
        raise ValueError("Require max_production 2..4 and no larger than max_final")
    pairs=incoming_pairs(flavours,initial)
    if not 0<=depth<=5 or not 2<=max_final<=5 or limit<1:
        raise ValueError('Require depth 0..5, max_final 2..5 and a positive limit')
    table=decay_table(t)
    if bool(virtual_parents)!=bool(via):
        raise ValueError('Specify both --virtual-parent and --via')
    virtual={}
    for parent in sorted(conjugates(t,virtual_parents)):
        for leaves,trees in decay_trees(t,parent,via,max_final=max_final,limit=limit).items():
            virtual[(parent,*leaves)]=trees
            table.setdefault(parent,[]).append(leaves)

    def has_bsm(decay):
        return (any(x not in t.sm for x in decay) or
                any(x not in t.sm for tree in virtual.get(decay,()) for x in internal(tree)))

    def daughters(roots,d,budget):
        if not roots:
            yield (),()
            return
        if budget<len(roots):
            return
        for x,dx in expand(roots[0],d,budget-len(roots)+1):
            for y,dy in daughters(roots[1:],d,budget-len(x)):
                yield x+y,dx+dy

    @lru_cache(None)
    def expand(p,d,budget):
        out={((p,),())}
        if d and budget>=2:
            for roots in table.get(p,()):
                for leaves,steps in daughters(roots,d-1,budget):
                    history=tuple(sorted(((p,*roots),)+steps))
                    if consistent(t,history):
                        out.add((tuple(sorted(leaves)),history))
                        if len(out)>limit:
                            raise ValueError('Decay limit exceeded. Reduce depth or max_final')
        return sorted(out)

    states={}
    histories={}
    records=[]
    channels=production(t,flavours)
    def mass(x):
        return '0' if t.base[x] in MASSLESS else 'm('+t.mass_key[x]+')'

    @lru_cache(None)
    def reaches_bsm(p,d):
        return p not in t.sm or (d>0 and any(has_bsm((p,*roots)) or any(reaches_bsm(x,d-1) for x in roots)
                                             for roots in table.get(p,())))

    def keep_sm(primary):
        return include_sm or (len(primary)<max_final and any(reaches_bsm(x,depth) for x in primary))

    def processes():
        for (incoming,primary),paths in sorted(channels.items()):
            if incoming in pairs:
                yield incoming,primary,paths,{bool(h and h not in t.sm) for _,h in paths}
        if max_production>2:
            yield from direct(t,pairs,max_production,keep_sm)

    def combine(remaining,budget,leaves=(),history=()):
        if not remaining:
            yield tuple(sorted(leaves)),tuple(sorted(history))
            return
        for final,decays in expand(remaining[0],depth,budget-len(remaining)+1):
            if decays and not consistent(t,history+decays):
                continue
            yield from combine(remaining[1:],budget-len(final),leaves+final,history+decays)

    counts=Counter()
    for incoming,primary,paths,flags in processes():
        bsm_primary=any(p not in t.sm for p in primary)
        if bsm_primary:
            category='BSM_EXTERNAL'
        elif True in flags:
            category='SM_MODIFIED' if False in flags else 'BSM_INDUCED'
        else:
            category='SM_ONLY'
        if category=='SM_ONLY' and not keep_sm(primary):
            continue
        if primary not in histories:
            ids=set()
            for final,decays in combine(primary,max_final):
                ids.add((final,decays))
                if len(ids)>limit:
                    raise ValueError('History limit exceeded')
            histories[primary]=sorted(ids)
        branches=[]
        for final,decays in histories[primary]:
            if category=='SM_ONLY' and not include_sm and not any(map(has_bsm,decays)):
                continue
            key=(final,decays)
            if key not in states:
                states[key]=len(states)
            branches.append(states[key])
        if branches:
            counts[len(primary)]+=1
            if not summary:
                threshold=('sqrt(shat) = '+mass(primary[0]) if len(primary)==1 else
                           'sqrt(shat) >= '+' + '.join(map(mass,primary)))
                record=dict(initial=incoming,primary=primary,production_class=category,
                            threshold=threshold,histories=branches)
                if len(primary)<=2:
                    record['paths']=sorted(paths)
                else:
                    record['trees']=[dict(steps=path,bsm=new,features=tags(t,incoming,primary,path))
                                     for path,new in sorted(paths)]
                records.append(record)
        if len(states)>limit:
            raise ValueError('History limit exceeded')
    results=[]
    for final,decays in states:
        result=signature(t,final)
        if any(d in virtual for d in decays):
            result['virtual_trees']=[dict(decay=d,trees=virtual[d]) for d in decays if d in virtual]
        result.update(origin='cascade' if decays else 'direct',bsm_decay=any(map(has_bsm,decays)),
                      decays=decays,conditions=sorted(set(
            f'{mass(p)} > '+ ' + '.join(map(mass,roots)) for p,*roots in decays)))
        results.append(result)
    labels=sorted({x['inclusive'] for x in results})
    by_origin={key:sorted({x['inclusive'] for x in results if x['origin']==key})
               for key in ('direct','cascade')}
    result=dict(status='tree_candidates',components=t.components,flavours=flavours,depth=depth,max_final=max_final,
                max_production=max_production,initial=pairs[0] if initial else None,
                primary_counts=dict(sorted(counts.items())),primary_count=sum(counts.values()),
                history_count=len(results),by_origin=by_origin,
                include_sm=include_sm,signatures=labels,signature_id=digest(labels))
    if virtual_parents:
        result.update(virtual_parents=sorted(conjugates(t,virtual_parents)),via=sorted(conjugates(t,via)),
                      virtual_signatures=sorted({x['inclusive'] for x in results if 'virtual_trees' in x}))
    if not summary:
        result.update(production=records,histories=results)
    return result
