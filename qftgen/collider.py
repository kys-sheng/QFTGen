"""Structural two-beam signatures from physical vertices. All vertex legs point out."""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction
from .cache import digest
from .virtual import conjugates, decay_trees, internal, describe
from .multibody import direct, beam_selection, partons, tags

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
        self.parameters = defaultdict(set)
        self.factors = defaultdict(set)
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

    def add(self,*legs,parameter=None,factors=(),complex_parameter=False):
        if len(legs) not in (3,4) or sum(self.charge[x] for x in legs):
            raise ValueError(f'Invalid vertex or electric charge mismatch {legs}')
        # Compiled slots are fields, whereas physical labels are outgoing
        # particles. A field creates its antiparticle on an outgoing leg.
        direct = tuple(sorted(legs))
        dual = tuple(sorted(self.anti[x] for x in legs))
        for vertex, conjugate in ((direct, True), (dual, False)):
            self.vertices.add(vertex)
            terms = list(factors)
            if parameter:
                self.parameters[vertex].add(parameter)
                terms.append(parameter + ('*' if complex_parameter and conjugate else ''))
            if terms:
                self.factors[vertex].add(tuple(sorted(terms)))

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
        t.add('W+',l+'-',n+'~',factors=('g_2',))
        t.add('Z',n,n+'~',factors=('g_Z',))
    for x in UP+DOWN+tuple(l+'-' for l in LEPTONS):
        for v in ('a','Z','h'):
            t.add(v,x,t.anti[x],factors=({'a':'e','Z':'g_Z','h':'y_'+x.rstrip('-')}[v],))
        if x in UP+DOWN:
            t.add('g',x,x+'~',factors=('g_s',))
    for u,d in product(UP,DOWN):
        t.add('W+',u+'~',d,parameter=f'V_{u}{d}',complex_parameter=True,factors=('g_2',))
    for x in ('g','h'):
        t.add(x,x,x,factors=('g_s',) if x=='g' else ('lambda_H','vev'))
        t.add(x,x,x,x,factors=('g_s','g_s') if x=='g' else ('lambda_H',))
    for x,y in [('W+','W-'),('Z','Z')]:
        factors=('g_2' if x=='W+' else 'g_Z',)*2
        t.add(x,y,'h',factors=factors+('vev',))
        t.add(x,y,'h','h',factors=factors)
    neutral={'a':'e','Z':'g_WWZ'}
    for v in ('a','Z'):
        t.add('W+','W-',v,factors=(neutral[v],))
        for w in ('a','Z'):
            t.add('W+','W-',v,w,factors=(neutral[v],neutral[w]))
    t.add('W+','W-','W+','W-',factors=('g_2','g_2'))
    t.sm=set(t.anti)
    return t


def production(t,flavours=5,*,pairs=None):
    """Index cubic currents by their open leg and enumerate both exchange cuts."""
    beam=partons(flavours) if pairs is None else None
    selected=None if pairs is None else {tuple(sorted(pair)) for pair in pairs}
    channels=defaultdict(set)
    ends=defaultdict(set)
    def emit(initial,final,topology,mediator=''):
        incoming=tuple(sorted(t.anti[x] for x in initial))
        if selected is None:
            if not set(incoming)<=beam:
                return
        elif incoming not in selected:
            return
        if len(final)==1 and not consistent(t,[(final[0],*incoming)]):
            return
        channels[incoming,tuple(sorted(final))].add((topology,mediator))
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


def catalogue(t,*,flavours=5,depth=2,max_final=None,include_sm=False,limit=200000,
              max_production=2,initial=None,summary=False,virtual_parents=(),via=(),
              auto_mediators=False,include_sm_mediators=False,max_decay=5,max_virtual=3,
              primary_filter=None,compressed=False,beam_a=None,beam_b=None,mechanisms=False,
              dependencies=False):
    deps=None
    if dependencies:
        from .dependencies import Dependencies
        deps=Dependencies(t,limit)
    strip_details=dependencies and summary and not compressed and not mechanisms
    if strip_details:
        summary=False
    if mechanisms and (summary or compressed):
        raise ValueError('--mechanisms requires full output. Omit --summary and --compressed')
    if max_final is None:
        max_final=10 if auto_mediators else 5
    if max_production not in (2,3,4) or max_production>max_final:
        raise ValueError("Require max_production 2..4 and no larger than max_final")
    left,right,pairs=beam_selection(t,flavours,initial,beam_a,beam_b)
    if not 0<=depth<=5 or not 2<=max_final<=10 or limit<1:
        raise ValueError('Require depth 0..5, max_final 2..10 and a positive limit')
    if not 2<=max_decay<=5 or not 1<=max_virtual<=3:
        raise ValueError('Require max_decay 2..5 and max_virtual 1..3')
    if primary_filter is not None:
        if not 1<=len(primary_filter)<=max_production or not set(primary_filter)<=set(t.anti):
            raise ValueError('Invalid primary particle selection')
        primary_filter=tuple(sorted(primary_filter))
    table=decay_table(t)
    if auto_mediators:
        if via:
            raise ValueError('Choose automatic mediators or explicit --via')
        virtual_parents=virtual_parents or (set(t.anti)-t.sm-t.stable)
        via=set(t.anti) if include_sm_mediators else set(t.anti)-t.sm
    elif include_sm_mediators or bool(virtual_parents)!=bool(via):
        raise ValueError('Specify both --virtual-parent and --via or use --auto-mediators')
    parents=conjugates(t,virtual_parents)
    allowed=conjugates(t,via)
    virtual={}
    # Expand only parents reached from a selected production channel.
    @lru_cache(None)
    def choices(parent):
        n=min(max_decay,max_final)
        if parent in parents and allowed and n>=3:
            trees_by_final=decay_trees(t,parent,allowed,max_final=n,limit=limit,max_virtual=max_virtual)
            for leaves,trees in trees_by_final.items():
                virtual[(parent,*leaves)]=trees
                table.setdefault(parent,[]).append(leaves)
        return table.get(parent,())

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
            for roots in choices(p):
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
    channels=production(t,flavours,pairs=pairs)
    def mass(x):
        return '0' if t.base[x] in MASSLESS else 'm('+t.mass_key[x]+')'

    @lru_cache(None)
    def reaches_bsm(p,d):
        return p not in t.sm or (d>0 and any(has_bsm((p,*roots)) or any(reaches_bsm(x,d-1) for x in roots)
                                             for roots in choices(p)))

    def keep_sm(primary):
        return include_sm or (len(primary)<max_final and any(reaches_bsm(x,depth) for x in primary))

    def processes():
        for (incoming,primary),paths in sorted(channels.items()):
            yield incoming,primary,paths,{bool(h and h not in t.sm) for _,h in paths}
        if max_production>2:
            yield from direct(t,pairs,max_production,keep_sm)

    def combine(remaining,budget,leaves=(),history=()):
        if not remaining:
            yield tuple(sorted(leaves)),tuple(sorted(history))
            return
        for final,decays in expand(remaining[0],depth,min(max_decay,budget-len(remaining)+1)):
            if decays and not consistent(t,history+decays):
                continue
            yield from combine(remaining[1:],budget-len(final),leaves+final,history+decays)

    if compressed:
        from .compressed import compress
        summary=True
        consume,compressed_result=compress(t,ORDER,parents|set(table),choices,virtual,has_bsm,signature,
                                           depth,max_decay,max_final,limit,deps)
    counts=Counter()
    for incoming,primary,paths,flags in processes():
        if primary_filter is not None and primary!=primary_filter:
            continue
        bsm_primary=any(p not in t.sm for p in incoming+primary)
        if bsm_primary:
            category='BSM_EXTERNAL'
        elif True in flags:
            category='SM_MODIFIED' if False in flags else 'BSM_INDUCED'
        else:
            category='SM_ONLY'
        if category=='SM_ONLY' and not keep_sm(primary):
            continue
        if compressed:
            retained,groups=consume(primary,category=='SM_ONLY' and not include_sm)
            if retained:
                counts[len(primary)]+=1
                if deps:
                    prod=deps.production(incoming,primary,paths)
                    for label,terms in groups.items():
                        deps.collect(label,prod,terms)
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
                            incoming_threshold='sqrt(shat) >= '+' + '.join(map(mass,incoming)),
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
    used=set()
    virtual_labels=set()
    minimum={}
    origins={'direct':set(),'cascade':set()}

    @lru_cache(None)
    def vertices(d):
        return min(1+sum(1 for _ in internal(tree)) for tree in virtual[d]) if d in virtual else 1

    @lru_cache(None)
    def details(d):
        return dict(decay=d,trees=virtual[d],diagrams=[describe(t,x) for x in virtual[d]])

    for final,decays in states:
        result=signature(t,final)
        label=result['inclusive']
        origin='cascade' if decays else 'direct'
        origins[origin].add(label)
        steps=sum(map(vertices,decays))
        minimum[label]=min(steps,minimum.get(label,steps))
        multi=[d for d in decays if d in virtual]
        if multi:
            used.update(multi)
            virtual_labels.add(label)
        if summary:
            continue
        if multi:
            result['virtual_trees']=[details(d) for d in multi]
        result.update(origin=origin,bsm_decay=any(map(has_bsm,decays)),
                      decays=decays,min_decay_vertices=steps,conditions=sorted(set(
            f'{mass(p)} > '+ ' + '.join(map(mass,roots)) for p,*roots in decays)))
        results.append(result)
    labels=sorted(minimum)
    by_origin={key:sorted(values) for key,values in origins.items()}
    result=dict(status='tree_candidates',components=t.components,flavours=flavours,depth=depth,max_final=max_final,
                max_production=max_production,initial=pairs[0] if initial else None,
                primary_counts=dict(sorted(counts.items())),primary_count=sum(counts.values()),
                history_count=len(states),by_origin=by_origin,
                include_sm=include_sm,signatures=labels,signature_id=digest(labels))
    result.update(beam_a=left,beam_b=right,incoming_pairs=pairs)
    if primary_filter:
        result['primary_filter']=primary_filter
    if virtual_parents or auto_mediators:
        result.update(virtual_parents=sorted(parents),via=sorted(allowed),
                      auto_mediators=auto_mediators,max_virtual=max_virtual,
                      used_mediators=sorted({x for d in used for tree in virtual[d] for x in internal(tree)}),
                      virtual_signatures=sorted(virtual_labels),min_decay_vertices=dict(sorted(minimum.items())))
    result["max_decay"]=max_decay
    if compressed:
        result.update(compressed_result())
        result['signature_id']=digest(result['signatures'])
    if not summary:
        result.update(production=records,histories=results)
        if mechanisms or deps:
            from .mechanisms import index
            result.update(index(t,result))
            if deps:
                deps.full(result)
    if deps:
        result['signature_dependencies']=deps.summary()
        result['factor_sources']=deps.sources()
        if strip_details:
            for key in ('production','histories','signature_index','vertex_index'):
                del result[key]
    return result
