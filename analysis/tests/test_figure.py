# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import matplotlib.pyplot as plt
import pytest

from eikonal.figure import DISTANCE_CMAP, DRAINAGE_CMAP, Layout, _colour_scale
from eikonal.plotting import PAPER_STYLE

plt.switch_backend("Agg")


def test_the_labels_of_a_colour_scale_surround_it_without_overlap() -> None:
    lay = Layout()
    with plt.rc_context(PAPER_STYLE):
        fig = plt.figure(figsize=(lay.width, lay.height))
        ax = _colour_scale(fig, lay, 2.0, 1.0, 2.5, DISTANCE_CMAP, ("low", "high"), "name")
        fig.canvas.draw()
        bar = ax.get_window_extent()
        low, high = (text.get_window_extent() for text in ax.texts)
        name = ax.xaxis.label.get_window_extent()
    plt.close(fig)
    assert bar.width / fig.dpi == pytest.approx(2.5)
    assert low.x1 < bar.x0 and bar.x1 < high.x0
    assert name.y1 < bar.y0
    assert not name.overlaps(low) and not name.overlaps(high)


def test_both_colour_scales_are_lightest_where_no_channel_is_predicted() -> None:
    def lightness(rgba: tuple[float, float, float, float]) -> float:
        return sum(rgba[:3])

    assert lightness(DISTANCE_CMAP(1.0)) > lightness(DISTANCE_CMAP(0.0))
    assert lightness(DRAINAGE_CMAP(0.0)) > lightness(DRAINAGE_CMAP(1.0))


def test_the_cardiac_panels_fit_between_the_page_edge_and_the_score_panel() -> None:
    lay = Layout()
    assert lay.drainage_key_width < lay.hearts_width < lay.plot_left - lay.axis_margin
    assert 0.0 < lay.heart_bottom < lay.heart_top < lay.map_bottom
