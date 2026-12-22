"""Rebuild every bundled benchmark and check successful component exports."""
from pathlib import Path
import tempfile
from qftgen import Model,compile_model,export_ufo

def main():
    with tempfile.TemporaryDirectory() as d:
        for path in sorted((Path(__file__).parent/'benchmarks').glob('*.yaml')):
            m=Model.load(path)
            data=compile_model(m)
            out=export_ufo(m,data,Path(d)/('ufo_'+path.stem),diagonal=True)
            print(path.stem,len(out['particles']),len(out['vertices']),len(out['set_to_zero']),out['counts'],flush=True)

if __name__=='__main__':
    main()
