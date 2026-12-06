"""Handle empty and small clustering inputs in the pinned LorBin 0.1.0 package."""

from importlib.util import find_spec
from pathlib import Path


def replace_once(source, before, after):
    code = source.read_text()
    if code.count(before) != 1:
        raise SystemExit(f'LorBin 0.1.0 compatibility check did not match {source.name}')
    source.write_text(code.replace(before, after, 1))


package = Path(find_spec('lorbin.lorbin').origin).parent
replace_once(
    package / 'lorbin.py',
    '''    latent = df.values
    if not contig2marker:
        logger.info("no markers")
''',
    '''    latent = df.values
    if not contig2marker or len(contig_all) < 3:
        logger.info("No eligible marker-supported clusters")
        pd.DataFrame({'label': -1}, index=contig_all).to_csv(f'{outdir}/label.csv')
        return
''',
)
replace_once(
    package / 'cluster.py',
    'eps_p2[1]+0.5',
    'eps_p2[min(1, len(eps_p2) - 1)]+0.5',
)
replace_once(
    package / 'cluster.py',
    '    min_k_2 = min(200, recluster_latent.shape[0]-1)',
    '''    if len(recluster_index) < 2:
        return contig_labels, keep_label
    min_k_2 = min(200, recluster_latent.shape[0]-1)''',
)
replace_once(
    package / 'cluster.py',
    '    threds =eps_p2_2 +[0.1*eps_p2_2[0],0.3*eps_p2_2[0],0.5*eps_p2_2[0],10,15,30]',
    '''    threds = eps_p2_2 + [10, 15, 30]
    if eps_p2_2:
        threds.extend(factor * eps_p2_2[0] for factor in (0.1, 0.3, 0.5))''',
)
