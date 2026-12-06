"""Call the pinned CAMI tools with their native metric writers and no renderers."""

import math
import runpy
import shutil
import sys
from pathlib import Path


def skip_report(*args, **kwargs):
    return []


def amber_rand_index(confusion, bin_column, truth_column, count_column):
    # AMBER 2.0.8 narrows intermediate counts to uint32 on some inputs.
    # Keep the upstream calculation in Python integers so large pairs fit.
    def pairs(counts):
        return sum(math.comb(int(count), 2) for count in counts)

    total = math.comb(sum(map(int, confusion[count_column])), 2)
    if not total:
        return 0.0, 1.0
    intersection = pairs(confusion[count_column])
    bins = pairs(confusion.groupby(bin_column)[count_column].sum())
    genomes = pairs(confusion.groupby(truth_column)[count_column].sum())
    expected = bins * (genomes / total)
    denominator = (bins + genomes) / 2.0 - expected
    rand = (total - bins - genomes + 2 * intersection) / total
    return rand, (intersection - expected) / denominator if denominator else 1.0


def main():
    tool = sys.argv.pop(1)
    entrypoint = shutil.which(f'{tool}.py')
    if entrypoint is None:
        sys.exit(f'{tool}.py is missing from the pinned image')
    sys.path.insert(0, str(Path(entrypoint).parent))
    # Each supported CLI writes its TSVs before invoking these rendering hooks.
    if tool == 'amber':
        from cami_amber import amber_html, plots
        from cami_amber.binning_classes import Metrics

        Metrics.compute_rand_index = staticmethod(amber_rand_index)
        plots.plot_genome_binning = skip_report
        plots.plot_taxonomic_binning = skip_report
        amber_html.create_html = skip_report
    elif tool == 'opal':
        from cami_opal import html_opal, plots

        plots.plot_beta_diversity = skip_report
        plots.plot_rarefaction_curves = skip_report
        plots.plot_all = skip_report
        html_opal.create_html = skip_report
    else:
        sys.exit(f'Unsupported table-only tool {tool}')
    runpy.run_path(entrypoint, run_name='__main__')


if __name__ == '__main__':
    main()
