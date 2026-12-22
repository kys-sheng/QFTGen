"""Standalone LaTeX for both spinor conventions."""
import sympy as s
import re
from itertools import product

GREEK=set("alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi pi rho sigma tau upsilon phi chi psi omega Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega".split())
PARAM={"mass2":r"\mu^2","mass":"m","quartic":r"\lambda","cubic":r"\kappa","tadpole":"t","mix":r"\xi","yukawa":"y"}


def coupling(name):
    key,_,number=name.rpartition("_")
    return PARAM.get(key,key)+"_{"+number+"}"



def label(name):
    if name.endswith("*"):
        return "("+label(name[:-1])+r")^{*}"
    if name.endswith("^c"):
        return "("+label(name[:-2])+r")^{c}"
    if name.endswith((".L",".Rc")):
        x=label(name.split(".")[0])
        return "{"+x+"}_{L}" if name.endswith(".L") else "("+x+"_{R})^{c}"
    match=re.fullmatch(r"(.+?)\[(\d+)\]",name)
    if match:
        return "{"+label(match[1])+"}^{("+match[2]+")}"
    if name=="Chi": return r"\chi"
    if name in GREEK: return "\\"+name
    if len(name)==1 and name.isalpha(): return name
    return r"\mathrm{"+name.replace("_",r"\_")+"}"


def indexed(name,i):
    return "{"+label(name)+"}_{i_{"+str(i+1)+"}}"


def kinetic(m,t,four):
    if "factors" in t:
        a,b = t["factors"][0],t["factors"][-1]
        if a != b:
            return r"-\tfrac12 "+coupling(t["parameter"])+r" F_{"+label(a)+r"\mu\nu} F_{"+label(b)+r"}^{\mu\nu}"
        return r"-\tfrac14 F^{a}_{"+label(a)+r"\mu\nu} F_{"+label(a)+r"}^{a\mu\nu}"
    k = t["slot"]
    x = label(k)
    if t["kind"]=="weyl":
        if four:
            p = label(m.slots[k].spinor)
            return r"+i\overline{"+p+r"}\gamma^\mu D_\mu(P_L "+p+")"
        return r"+i("+x+r")^\dagger \bar\sigma^\mu D_\mu "+x
    real = t["kind"]=="real_scalar"
    return ("+"+(r"\tfrac12 " if real else "")+r"(D_\mu "+x+
            (r")^T" if real else r")^\dagger")+r"(D^\mu "+x+")")


def interaction(m,t,four):
    names = t["slots"]
    div = -1/s.Rational(t["prefactor"])
    factor = "" if div==1 else r"\tfrac{1}{"+str(div)+"}"
    coef = factor+coupling(t["parameter"])+r"\,"+tensor(t)
    fields = [indexed(k,i) for i,k in enumerate(names)]
    if "spin_contraction" in t:
        if four:
            a,b = [m.slots[k] for k in names[:2]]
            bar = a.spinor
            if a.source!="majorana":
                bar = bar[:-2] if bar.endswith("^c") else bar+"^c"
            pair = r"\overline{"+indexed(bar,0)+r"} P_L "+indexed(b.spinor,1)
        else:
            pair = "("+fields[0]+r")^T\epsilon "+fields[1]
        fields = fields[2:]+[pair]
    term = coef+r"\,"+r"\,".join(fields)
    return "-" + (r"\left["+term+r"+\mathrm{h.c.}\right]" if t["add_hc"] else term)


def tensor(t):
    return r"C^{("+t["tensor_id"][1:]+r")}_{"+",".join(
        "i_{"+str(j+1)+"}" for j in range(len(t["slots"])))+"}"


PAIRS=((0,1,2,3),(0,2,1,3),(0,3,1,2))


def paired(model,t):
    """Recognize doublet x vector quartics by exact sparse reconstruction."""
    if len(t["slots"])!=4: return
    dims=[tuple(x for x in model.slots[k].dims if x!=1) for k in t["slots"]]
    if len(set(dims))!=1 or len(dims[0])!=2 or dims[0][0]!=2: return
    n=dims[0][1]
    if any(d!=2*n for d in t["shape"]): return
    star=[k.endswith("*") for k in t["slots"]]
    def entry(a,i,j):
        return int(a[i]==a[j]) if star[i]!=star[j] else a[j]-a[i]
    def weak(a,p):
        i,j,k,l=p
        return entry(a,i,j)*entry(a,k,l)
    rows=list(product(range(2),repeat=4))
    basis=s.Matrix([[weak(a,p) for p in PAIRS[:2]] for a in rows])
    piv=basis.T.rref()[1]
    if len(piv)!=2: return
    inv=basis[list(piv),:].inv()
    try: raw={tuple(idx):s.Rational(v) for idx,v in t["tensor"]}
    except (ValueError,TypeError): return
    result={}
    form=[]
    for z,(i,j,k,l) in enumerate(PAIRS,1):
        def index(a,u,v):
            return tuple(n*x+(u if b in (i,j) else v) for b,x in enumerate(a))
        c=inv*s.Matrix([raw.get(index(rows[b],0,1),0) for b in piv])
        for a,val in zip(rows,basis*c):
            if val:
                for u,v in product(range(n),repeat=2):
                    idx=index(a,u,v)
                    result[idx]=result.get(idx,0)+val
        form.append(s.Symbol("D_"+str(z))*(c[0]*s.Symbol("U")+c[1]*s.Symbol("V")))
    if raw!={k:v for k,v in result.items() if v}: return
    def pair(i,j):
        return (r"\delta" if star[i]!=star[j] else r"\epsilon")+"_{a_"+str(i+1)+" a_"+str(j+1)+"}"
    return n,[pair(i,j)+pair(k,l) for i,j,k,l in PAIRS[:2]],s.latex(sum(form))


def compact(model,operators):
    lines=[r"\clearpage",r"\subsection*{Contractions}",
           r"Slot indices start at $i_1$. Component values start at zero. Full sparse tensors are in the JSON output."]
    seen=set()
    for t in operators:
        d=t["shape"][0]
        lhs=r"C^{("+t["tensor_id"][1:]+")}"
        if len(t["shape"])==2 and t["shape"][1]==d and len(t["tensor"])==d and all(
                list(idx)==[i,i] and v=="1" for i,(idx,v) in enumerate(t["tensor"])):
            lines.append(r"\par $"+tensor(t)+r"=\delta_{i_1 i_2}$"+r" for $"+coupling(t["parameter"])+r"$ ($"+str(d)+r"$ components).")
            continue
        found=paired(model,t)
        if found:
            n,(u,v),form=found
            if n not in seen:
                lines.append(r"""\par\medskip For the following quartics, split $i_r="""+str(n)+r"""a_r+b_r$,
where $a_r=0,1$ and $0\le b_r<"""+str(n)+r"""$. Use $\epsilon_{01}=+1$ and
\[
D_1=\delta_{b_1 b_2}\delta_{b_3 b_4},\quad
D_2=\delta_{b_1 b_3}\delta_{b_2 b_4},\quad
D_3=\delta_{b_1 b_4}\delta_{b_2 b_3}.
\]
The following $U,V$ are defined separately for each row.""")
                seen.add(n)
            lines.append(r"\["+lhs+"="+form+r",\qquad U="+u+r",\quad V="+v+r".\]")
        else:
            lines.append(r"\par $"+tensor(t)+r"$ for $"+coupling(t["parameter"])+r"$ has "+
                         str(len(t["tensor"]))+r" nonzero entries. See JSON tensor ID \texttt{"+t["tensor_id"]+"}.")
    return lines


def formulas(m,terms):
    from .cache import scalar
    lines=[r'\clearpage\subsection*{Factorized contractions}',
           r'Each $B_j$ is a single-group tensor from the JSON library. Products act on the same ordered field slots, with each slot index split in gauge declaration order (last factor fastest). Singlet indices are zero.']
    for t in terms:
        expr=sum(scalar(v)*s.prod(s.Symbol('B_'+b[1:]) for b in ids) for v,ids in t['products'])
        lines.append(r'\par\noindent $C^{('+t['tensor_id'][1:]+')}='+s.latex(expr)+r'$\par')
    return lines

def latex(model,data,*,components=False):
    if components and 'library' in data:
        from .compact import expanded
        data=expanded(model,data)
    lines = [r"""\documentclass[11pt]{article}
\usepackage{amsmath,amssymb}
\usepackage[margin=18mm]{geometry}
\allowdisplaybreaks
\begin{document}
\section*{"""+label_text(model.spec.get("model","QFTGen"))+r"""}
The two expressions below describe the same theory. Repeated internal
indices are summed. Gauge generators are anti-Hermitian.
\[
 D_\mu=\partial_\mu+\sum_G g_G A^a_{G\mu}T_G^a,\qquad
 F^a_{G\mu\nu}=\partial_\mu A^a_{G\nu}-\partial_\nu A^a_{G\mu}
 +g_G f_G^{abc}A^b_{G\mu} A^c_{G\nu}.
\]
Each $g_G$ is named $\mathrm{g\_}G$ in the parameter file.
The charge-conjugated right slot is denoted by $(\Psi_R)^c$ for a field $\Psi$.
We use $\epsilon_{12}=1$, $C=i\gamma^2\gamma^0$ and the chiral basis.
Each h.c.\ conjugates the entire term inside the brackets.
"""]
    for four,title in [(False,"Two"),(True,"Four")]:
        terms = [kinetic(model,t,four) for t in data["kinetic"]]
        terms += [interaction(model,t,four) for t in data["operators"]]
        if four: lines.append(r"\clearpage")
        lines.append(r"\subsection*{"+title+r"-component convention}")
        lines.append(r"\begin{align*}")
        lines.append(r"\mathcal L={}&"+("\\\\\n &").join(terms or ["0"]))
        lines.append(r"\end{align*}")
    if data["operators"]:
        lines.extend((formulas if "library" in data else compact)(model,data["operators"]))
    if components and data["operators"]:
        lines += [r"\subsection*{Component tables}",
                  r"\raggedright Zero-based indices. Unlisted entries vanish. Identical values are grouped."]
    for t in (data["operators"] if components else []):
        by_value = {}
        for idx,v in t["tensor"]:
            by_value.setdefault(v,[]).append("("+",".join(map(str,idx))+")")
        lines.append(r"\par\medskip\noindent $"+tensor(t)+r"$ for $"+
                     coupling(t["parameter"])+r"$\par")
        for value,items in by_value.items():
            lines.append(r"\noindent Value $\mathtt{"+value.replace("**",r"\mathbin{\uparrow}")+
                         r"}$ at "+", ".join("$"+i+"$" for i in items)+r".\par")
    return "\n".join(lines+[r"\end{document}",""])


def label_text(x):
    return "".join(c if c.isascii() and (c.isalnum() or c in " .-") else " " for c in str(x))
