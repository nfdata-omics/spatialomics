#!/usr/bin/env python3
"""Render filtered PCA scores as a MultiQC HTML fragment."""

import argparse
from html import escape
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio
from plotly.colors import qualitative


def pca_html(scores_path, variance_path):
    scores = pd.read_csv(scores_path, sep="\t", dtype=str, keep_default_na=False)
    variance = pd.read_csv(variance_path, sep="\t")
    explained = dict(zip(variance["PC"], variance["var"]))

    sample_column = "samples"
    metadata_columns = [
        column
        for column in scores.columns
        if column != sample_column and column not in explained
    ]
    x = pd.to_numeric(scores["PC1"])
    y = pd.to_numeric(scores["PC2"])

    hover_text = []
    for _, row in scores.iterrows():
        details = [f"Sample: {escape(str(row[sample_column]))}"]
        details.extend(
            f"{escape(column)}: {escape(str(row[column]))}"
            for column in metadata_columns
        )
        hover_text.append("<br>".join(details))

    figure = go.Figure()
    figure.add_trace(
        go.Scatter(
            x=x,
            y=y,
            mode="markers",
            name="All samples",
            marker={"color": "#808080", "size": 8},
            text=hover_text,
            hovertemplate="%{text}<extra></extra>",
            visible=True,
        )
    )

    trace_counts = []
    for column in metadata_columns:
        categories = scores[column].drop_duplicates().tolist()
        trace_counts.append(len(categories))
        for category_index, category in enumerate(categories):
            mask = scores[column].eq(category)
            figure.add_trace(
                go.Scatter(
                    x=x[mask],
                    y=y[mask],
                    mode="markers",
                    name=escape(category),
                    marker={
                        "color": qualitative.Dark24[
                            category_index % len(qualitative.Dark24)
                        ],
                        "size": 8,
                    },
                    text=[text for text, include in zip(hover_text, mask) if include],
                    hovertemplate="%{text}<extra></extra>",
                    visible=False,
                )
            )

    total_group_traces = sum(trace_counts)
    buttons = [
        {
            "label": "None",
            "method": "update",
            "args": [{"visible": [True] + [False] * total_group_traces}],
        }
    ]
    trace_offset = 1
    for column, count in zip(metadata_columns, trace_counts):
        visible = [False] * (total_group_traces + 1)
        visible[trace_offset : trace_offset + count] = [True] * count
        buttons.append(
            {
                "label": escape(column),
                "method": "update",
                "args": [{"visible": visible}],
            }
        )
        trace_offset += count

    figure.update_layout(
        template="plotly_white",
        height=600,
        margin={"t": 100, "b": 155, "l": 70, "r": 30, "autoexpand": False},
        xaxis_title=f"PC1 ({explained['PC1']:.1f}%)",
        yaxis_title=f"PC2 ({explained['PC2']:.1f}%)",
        showlegend=True,
        legend={
            "orientation": "h",
            "x": 0,
            "xanchor": "left",
            "y": -0.20,
            "yanchor": "top",
            "maxheight": 75,
        },
        updatemenus=[
            {
                "buttons": buttons,
                "direction": "down",
                "showactive": True,
                "x": 0,
                "xanchor": "left",
                "y": 1.18,
                "yanchor": "top",
            }
        ],
    )

    return pio.to_html(
        figure,
        full_html=False,
        include_plotlyjs=False,
        div_id="roi_pseudobulk_pca_plot",
        config={"responsive": True},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True, type=Path)
    parser.add_argument("--explained-variance", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    fragment = pca_html(args.scores, args.explained_variance)
    args.output.write_text(
        """<!--
parent_id: roi_pseudobulk
parent_name: ROI pseudobulk
id: roi_pseudobulk_pca
section_name: PCA
plot_type: html
-->
""" + fragment,
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
