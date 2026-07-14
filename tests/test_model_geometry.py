"""Pure-math tests for `rna_draw.gui.model.geometry`.

`reflect_indices`/`translate_indices`/`principal_angle` are plain functions
over coordinate lists -- no Qt, no `EditorModel` -- so they are tested here
in complete isolation from the model/GUI layers.
"""

from __future__ import annotations

import math

from rna_draw.gui.model.geometry import principal_angle, reflect_indices, translate_indices


def test_reflect_is_an_involution():
    x = [0.0, 1.0, 3.0, -2.0]
    y = [0.0, 2.0, -1.0, 4.0]
    nx, ny = reflect_indices(x, y, range(len(x)), 1.0, 1.0, 1.0, 0.5)
    rx, ry = reflect_indices(nx, ny, range(len(x)), 1.0, 1.0, 1.0, 0.5)
    for a, b in zip(x, rx):
        assert math.isclose(a, b, abs_tol=1e-9)
    for a, b in zip(y, ry):
        assert math.isclose(a, b, abs_tol=1e-9)


def test_reflect_preserves_pairwise_distances_within_the_set():
    x = [0.0, 1.0, 3.0, -2.0]
    y = [0.0, 2.0, -1.0, 4.0]
    nx, ny = reflect_indices(x, y, range(len(x)), 0.5, 0.5, 1.0, 1.0)
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            before = math.hypot(x[i] - x[j], y[i] - y[j])
            after = math.hypot(nx[i] - nx[j], ny[i] - ny[j])
            assert math.isclose(before, after, abs_tol=1e-9)


def test_reflect_untouched_indices_are_bit_identical():
    x = [0.0, 1.0, 2.0, 3.0]
    y = [0.0, 1.0, 2.0, 3.0]
    nx, ny = reflect_indices(x, y, [1, 2], 0.0, 0.0, 0.0, 1.0)
    assert nx[0] == x[0] and ny[0] == y[0]
    assert nx[3] == x[3] and ny[3] == y[3]
    assert (nx[1], ny[1]) != (x[1], y[1])


def test_reflect_degenerate_direction_is_a_noop_copy():
    x, y = [1.0, 2.0], [3.0, 4.0]
    nx, ny = reflect_indices(x, y, [0, 1], 0.0, 0.0, 0.0, 0.0)
    assert nx == x and ny == y
    assert nx is not x  # a copy, not the same list object


def test_translate_touches_only_the_given_indices():
    x = [0.0, 1.0, 2.0, 3.0]
    y = [0.0, 1.0, 2.0, 3.0]
    nx, ny = translate_indices(x, y, [1, 3], 5.0, -2.0)
    assert nx == [0.0, 6.0, 2.0, 8.0]
    assert ny == [0.0, -1.0, 2.0, 1.0]


def test_principal_angle_horizontal_bar_is_near_zero():
    x = [float(i) for i in range(-5, 6)]
    y = [0.0] * len(x)
    angle = principal_angle(x, y)
    assert angle is not None
    assert math.isclose(angle, 0.0, abs_tol=1e-6) or math.isclose(angle, math.pi, abs_tol=1e-6)


def test_principal_angle_vertical_bar_is_near_half_pi():
    x = [0.0] * 11
    y = [float(i) for i in range(-5, 6)]
    angle = principal_angle(x, y)
    assert angle is not None
    assert math.isclose(angle, math.pi / 2.0, abs_tol=1e-6)


def test_principal_angle_none_for_a_circle():
    n = 24
    x = [math.cos(2.0 * math.pi * k / n) for k in range(n)]
    y = [math.sin(2.0 * math.pi * k / n) for k in range(n)]
    assert principal_angle(x, y) is None


def test_principal_angle_none_for_empty_cloud():
    assert principal_angle([], []) is None


def test_principal_angle_in_zero_pi_range():
    x = [0.0, 1.0, 2.0, -1.0, -3.0]
    y = [0.0, 0.3, 0.5, -0.2, -0.6]
    angle = principal_angle(x, y)
    assert angle is not None
    assert 0.0 <= angle < math.pi
