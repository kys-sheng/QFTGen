import argparse
import sys
from . import export_ufo, reduction
import yaml
from . import compile_model, latex, __version__
import json
from pathlib import Path
from . import Model, report, algebra


def sparse(a):
    return [[i,j,str(x)] for (i,j),x in sorted(a.todok().items())]


def build(model, ordered=False, generators=False, tensor_format="auto"):
    data = {"model":model.spec.get("model"), "slots":{}, "contractions":[]}
    for k,x in model.slots.items():
        info = dict(type=x.source, four_component_parent=x.spinor, dimension=x.dimension,
                    factor_dimensions=dict(zip(model.groups,x.dims)),
                    discrete=dict(zip(model.moduli,x.discrete)))
        if generators:
            info["generators"] = {name:[sparse(a) for a in block]
                                  for name,block in zip(model.groups,x.blocks)}
        data["slots"][k] = info
    data["gauge_bosons"] = {}
    for g in model.spec.get("gauge_groups",[]):
        adj = algebra(g["group"],g.get("N",0))[1]
        item = {"dimension":len(adj)}
        if generators:
            item["adjoint"] = [sparse(a) for a in adj]
        data["gauge_bosons"][g["name"]] = item
    from .compact import Solver,choose_format
    engine=Solver(model) if choose_format(model,tensor_format)=='factorized' else None
    for names in model.spec.get("contractions",[]):
        if engine and len(names)<=4:
            data["contractions"].append(engine.report(names,ordered))
        else:
            data["contractions"].append(report(model,names,ordered))
    if engine and data['contractions']:
        data['contraction_library']=engine.library
    return data


def main():
    if sys.argv[1:2] == ["collider"]:
        from .collider_cli import main as collider_main
        return collider_main(sys.argv[2:])
    if sys.argv[1:2] == ["amplitude"]:
        from .amplitude_cli import main as amplitude_main
        return amplitude_main(sys.argv[2:])
    if sys.argv[1:2] and sys.argv[1] in ("generate","stats","extract"):
        from .dataset import main as dataset_main
        return dataset_main(sys.argv[1:])
    parser = argparse.ArgumentParser(description=f"QFTGen v{__version__}. Use collider for symbolic two-beam signatures, amplitude for scalar, fermion and gauge trees, or generate, stats and extract for datasets.")
    parser.add_argument("--ufo",type=Path,help="Fresh Python package directory for component UFO")
    parser.add_argument("--color",help="Pack this SU(3) gauge factor using native UFO color tensors")
    parser.add_argument("--diagonal",action="store_true",help="Allow zero tadpoles, off-diagonal masses and kinetic mixing in UFO")
    parser.add_argument("--max-vertices",type=int,default=100000)
    parser.add_argument("--relations",action="store_true",help="Include raw invariant bases and projection matrices in JSON")
    parser.add_argument("--version",action="version",version=__version__)
    parser.add_argument("--build",action="store_true",help="Enumerate all supported operators")
    parser.add_argument("--tex",type=Path,help="Standalone LaTeX output (implies --build)")
    parser.add_argument("--tensor-format",choices=("auto","expanded","factorized"),default="auto")
    parser.add_argument("--tex-components",action="store_true",help="Include explicit tensor entries in LaTeX")
    parser.add_argument("input",type=Path)
    parser.add_argument("-o","--output",type=Path)
    parser.add_argument("--ordered",action="store_true",help="Ignore identical-field statistics")
    parser.add_argument("--generators",action="store_true",help="Include generator matrices")
    args = parser.parse_args()
    try:
        model = Model.load(args.input)
        auto = args.ufo or args.relations or args.build or args.tex or "contractions" not in model.spec
        if auto and args.ordered:
            parser.error("--ordered requires explicit contractions without --build")
        paths = [p.resolve() for p in (args.input,args.output,args.tex) if p]
        if len(set(paths)) != len(paths):
            parser.error("Use separate input, JSON and TeX paths")
        data = build(model,args.ordered,args.generators or auto,args.tensor_format)
        if auto:
            data["lagrangian"] = compile_model(model,tensor_format=args.tensor_format)
        if args.relations:
            data["reduction"] = reduction(model,tensor_format=args.tensor_format)
        if args.ufo:
            target = args.ufo.resolve()
            if any(p==target or target in p.parents for p in paths):
                parser.error("Keep input and output files outside the UFO package")
        text = json.dumps(data,indent=2)+"\n"
        if args.tex:
            args.tex.write_text(latex(model,data["lagrangian"],components=args.tex_components))
        if args.output:
            if args.output.resolve()==args.input.resolve():
                parser.error("Use a separate output path")
            args.output.write_text(text)
        else:
            print(text,end="")
        if args.ufo:
            info = export_ufo(model,data["lagrangian"],args.ufo,diagonal=args.diagonal,limit=args.max_vertices,color=args.color)
            print("UFO component vertices",info["counts"],file=sys.stderr)
            if info["set_to_zero"]:
                print("UFO terms fixed to zero",list(info["set_to_zero"]),file=sys.stderr)
    except (ValueError,TypeError,KeyError,OSError,yaml.YAMLError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
