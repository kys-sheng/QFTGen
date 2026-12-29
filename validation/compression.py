"""Run from the repository root with python -m validation.compression."""
import json

from qftgen import Model
from qftgen.collider import catalogue
from qftgen.collider_sm import project


def run():
    output = []
    for model, options, compare in [
        ('sm_leptoquark', dict(max_decay=3), True),
        ('sm_virtual', dict(primary_filter=['R','R~'], depth=1, max_decay=4), True),
        ('sm_leptoquark', {}, False),
    ]:
        theory = project(Model.load(f'examples/{model}.yaml').spec)
        result = catalogue(theory, auto_mediators=True, compressed=True, **options)
        row = dict(model=model, auto_mediators=True, options=options,
                   signature_count=result['signature_count'], signature_id=result['signature_id'],
                   peak_branch_states=result['peak_branch_states'])
        if compare:
            reference = catalogue(theory, auto_mediators=True, summary=True, **options)
            for key, value in reference.items():
                if key != 'history_count' and result[key] != value:
                    raise ValueError(f'{model} differs in {key}')
            row['exhaustive_histories'] = reference['history_count']
            row['compared_to_exhaustive'] = True
        else:
            row['compared_to_exhaustive'] = False
        output.append(row)
    return output


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
