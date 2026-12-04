"""Call the pinned CAMI tools with their native metric writers and no renderers."""

import runpy
import shutil
import sys
from pathlib import Path


def skip_report(*args, **kwargs):
    return []


def main():
    tool = sys.argv.pop(1)
    entrypoint = shutil.which(f'{tool}.py')
    if entrypoint is None:
        sys.exit(f'{tool}.py is missing from the pinned image')
    sys.path.insert(0, str(Path(entrypoint).parent))
    # Each supported CLI writes its TSVs before invoking these rendering hooks.
    if tool == 'amber':
        from cami_amber import amber_html, plots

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
