
import importlib
import importlib.metadata
import argparse
import sys
import yaml

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio
pio.templates.default = "plotly_white"

def collect_qc_metrics_files(metrics_files, output_file):
    """
    Collect QC metrics from metrics summary files.

    Parameters
    ----------
    metrics_files : list of str
        List of file paths to metrics summary CSV files.

    output_file : str
        Path to output combined QC metrics CSV file.

    Returns
    -------
    None
        Saves the combined annotated metrics to a unique CSV file.
    """

    # Read all the metrics csv file with Pandas and store them in a list of DataFrames
    dfs = []
    for file in metrics_files:
        df = pd.read_csv(file)
        dfs.append(df)

    # Concatenate all DataFrames
    combined = pd.concat(dfs, ignore_index=True)

    # Save to a single CSV file
    combined.to_csv(output_file, index=False)


def plot_qc_distributions(
    annotated_obs_files,
    output_file,
    min_counts=None,
    min_genes=None,
    max_mt=None,
):
    """
    Plot QC distributions from annotated obs summary files.

    Parameters
    ----------
    annotated_obs_files : list of str
        List of file paths to annotated obs summary CSV files.

    output_file : str
        Path to output HTML file containing QC distribution plots.

    min_counts : int, optional
        Minimum counts threshold to draw on the total counts histogram.

    min_genes : int, optional
        Minimum genes threshold to draw on the detected genes histogram.

    max_mt : int, optional
        Maximum mitochondrial counts percentage threshold to draw on the
        mitochondrial percentage histogram.

    Returns
    -------
    None
        Saves the QC distribution plots to an HTML file.
    """

    # Read all the annotated obs csv file with Pandas and store them in a list of DataFrames
    dfs = []
    for file in annotated_obs_files:
        df = pd.read_csv(file)
        dfs.append(df)

    # Concatenate all DataFrames
    combined = pd.concat(dfs, ignore_index=True)

    metrics = ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    thresholds = {
        "total_counts": (min_counts, "Min counts"),
        "n_genes_by_counts": (min_genes, "Min genes"),
        "pct_counts_mt": (max_mt, "Max mt"),
    }

    with open(output_file, "w", encoding="utf-8") as f:
        f.write("<html><head><meta charset='utf-8'><title>QC plots</title></head><body>\n")

        for i, metric in enumerate(metrics):

            threshold, threshold_label = thresholds[metric]
            fig = qc_histogram_figure(combined, metric, threshold, threshold_label)
            if i == 0:
                f.write(fig.to_html(full_html=False, include_plotlyjs="cdn"))
            else:
                f.write(fig.to_html(full_html=False, include_plotlyjs=False))

        f.write("</body></html>\n")


def qc_histogram_figure(combined, metric, threshold=None, threshold_label=None):
    """Create an interactive normalized histogram without embedding raw observations."""
    fig = go.Figure()
    logarithmic = metric == "total_counts"
    fig.update_layout(
        title=metric,
        xaxis_title=metric,
        xaxis_type="log" if logarithmic else "linear",
        yaxis_title="Fraction of observations",
        barmode="overlay",
        bargap=0,
        hovermode="x unified",
        legend_title_text="Sample",
    )

    values = pd.to_numeric(combined[metric], errors="coerce")
    values = values.where(np.isfinite(values))
    plot_values = values.where(values > 0) if logarithmic else values
    if not plot_values.notna().any():
        fig.add_annotation(
            text="No positive observations" if logarithmic else "No finite observations",
            x=0.5, y=0.5, xref="paper", yref="paper", showarrow=False,
        )
        return fig

    lower = plot_values.min()
    upper = plot_values.groupby(combined["sample"], sort=False).quantile(
        0.99, interpolation="higher"
    ).max()
    target_bins = 2 * min(100, max(10, int(np.sqrt(plot_values.count()))))
    if lower == upper:
        # Give a point distribution a visible bar, including at zero on linear axes.
        if logarithmic:
            edges = np.array([lower / np.sqrt(10), upper * np.sqrt(10)])
        else:
            edges = np.array([max(0, lower - 0.5), upper + 0.5])
    elif logarithmic:
        edges = np.geomspace(lower, upper, target_bins + 1)
    elif metric == "n_genes_by_counts":
        # Half-integer edges keep each integer gene count entirely in one bin.
        bin_width = np.ceil((upper - lower + 1) / target_bins)
        edges = np.append(np.arange(lower - 0.5, upper + 0.5, bin_width), upper + 0.5)
    else:
        edges = np.linspace(lower, upper, target_bins + 1)

    fig.update_xaxes(range=np.log10(edges[[0, -1]]) if logarithmic else edges[[0, -1]])
    centers = (edges[:-1] + edges[1:]) / 2
    widths = edges[1:] - edges[:-1]

    palette = px.colors.qualitative.Plotly
    for index, (sample, sample_values) in enumerate(values.groupby(combined["sample"], sort=False)):
        sample_values = sample_values.dropna().to_numpy(dtype=float)
        if sample_values.size == 0:
            continue

        # A padded bin for a point distribution can extend past the percentile.
        visible_values = sample_values[sample_values <= upper] if lower == upper else sample_values
        counts, _ = np.histogram(visible_values, bins=edges)
        # Keep the full finite sample in the denominator, including the hidden tails.
        fractions = counts / sample_values.size
        customdata = np.column_stack((edges[:-1], edges[1:], counts, fractions))
        color = palette[index % len(palette)]
        fig.add_trace(
            go.Bar(
                x=centers,
                y=fractions,
                width=widths,
                name=str(sample),
                marker={"color": color, "line": {"width": 0}},
                opacity=0.4,
                customdata=customdata,
                hovertemplate=(
                    "sample=%{fullData.name}<br>"
                    f"{metric}=%{{customdata[0]:.3g}}-%{{customdata[1]:.3g}}<br>"
                    "count=%{customdata[2]:,}<br>"
                    "fraction=%{customdata[3]:.3f}<extra></extra>"
                ),
            )
        )

    if threshold is not None:
        in_range = edges[0] <= threshold <= edges[-1]
        if in_range:
            fig.add_shape(
                type="line",
                x0=threshold,
                x1=threshold,
                y0=0,
                y1=1,
                xref="x",
                yref="paper",
                line={"color": "black", "width": 2, "dash": "dash"},
            )
        if threshold_label is not None:
            label = f"{threshold_label} ({threshold:g})"
            x = np.log10(threshold) if logarithmic and in_range else threshold
            fig.add_annotation(
                x=x if in_range else 0.5,
                y=1,
                xref="x" if in_range else "paper",
                yref="paper",
                text=label if in_range else f"{label} · outside displayed range",
                showarrow=False,
                yanchor="bottom",
                font={"color": "black"},
            )

    return fig


def versions_yaml(process_name, list_of_libs=None):
    """
    Generate YAML formatted string with versions of relevant libraries.

    Parameters
    ----------
    process_name : str
        Process name to use as key in the versions dictionary.
    list_of_libs : list of str, optional
        List of specific library names to include in the versions dictionary.

    Returns
    -------
    str
        YAML formatted string containing library versions and Python version.
    """

    versions = {}
    versions[process_name] = {}

    versions[process_name]['python'] = f"{sys.version_info.major}" \
        f".{sys.version_info.minor}.{sys.version_info.micro}"

    for lib in list_of_libs:
        try:
            version = importlib.metadata.version(lib)
        except importlib.metadata.PackageNotFoundError:
            try:
                module = importlib.import_module(lib)
                version = getattr(module, '__version__', 'unknown')
            except (ImportError, AttributeError):
                version = None
        if version is not None:
            versions[process_name][lib] = version

    return yaml.dump(versions)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Spatial quality control")
    parser.add_argument("--qc-metrics", nargs="+",
                        help="List of QC metrics summary CSV files to collect")
    parser.add_argument("--annotated-obs", nargs="+",
                        help="List of annotated obs summary CSV files to collect")
    parser.add_argument("--versions-dict", type=str,
                        help="Return dictionary of versions used by the module and exit")
    parser.add_argument("--min-counts", type=int,
                        help="Minimum counts threshold for spot filtering")
    parser.add_argument("--min-genes", type=int,
                        help="Minimum genes threshold for spot filtering")
    parser.add_argument("--max-mt", type=int,
                        help="Maximum mitochondrial counts percentage threshold for spot filtering")
    args = parser.parse_args()

    if args.versions_dict:

        libs = [
            "numpy",
            "pandas",
            "plotly",
        ]
        print(versions_yaml(args.versions_dict, libs))

    else:

        qc_metrics_csv_files = args.qc_metrics
        collect_qc_metrics_files(qc_metrics_csv_files, "qc_metrics.csv")

        annotated_obs_csv_files = args.annotated_obs
        plot_qc_distributions(
            annotated_obs_csv_files,
            "qc_distributions.html",
            args.min_counts,
            args.min_genes,
            args.max_mt,
        )
