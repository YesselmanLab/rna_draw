import matplotlib.colors
import numpy as np

from rna_draw.parameters import RenderType

# xkcd color-name -> hex, sourced from matplotlib (identical to seaborn's
# xkcd_rgb: all 949 names, byte-identical hex values). Importing seaborn just
# for this dict dragged in scipy/pandas/IPython and cost ~1.3s of startup time;
# matplotlib is already a dependency, so we derive the same mapping from it and
# strip the "xkcd:" key prefix that matplotlib adds.
XKCD_RGB = {name.split(":", 1)[1]: hex_ for name, hex_ in matplotlib.colors.XKCD_COLORS.items()}

COLORS = {
    "r": [255 / 255, 102 / 255, 102 / 255],
    "g": [113 / 255, 188 / 255, 120 / 255],
    "b": [51 / 255, 153 / 255, 255 / 255],
    "y": [255 / 255, 211 / 255, 0 / 255],
    "c": [0 / 255, 255 / 255, 255 / 255],
    "m": [255 / 255, 0 / 255, 255 / 255],
    "w": [255 / 255, 255 / 255, 255 / 255],
    "e": [150 / 255, 150 / 255, 150 / 255],
    "o": [231 / 255, 115 / 255, 0 / 255],
}

#: Fill for a residue with NO reactivity data (missing value, or a restype the
#: user chose to ignore -- e.g. G/U under DMS). Deliberately a neutral gray so
#: "we have no measurement here" never reads as a low reactivity, and never
#: borrows the user's default fill (which would make unprobed indistinguishable
#: from merely-unstyled).
NO_DATA_GRAY = [150 / 255, 150 / 255, 150 / 255]


class Colorer(object):
    def __init__(self):
        self.seq = None
        self.ss = None
        self.color_str = None
        self.data = None
        self.render_type = None

    def get_rgb_colors(
        self, seq, ss, color_str=None, data=None, render_type=None, default_color=None
    ):
        if default_color is None:
            default_color = COLORS["e"]

        if len(seq) != len(ss):
            raise ValueError("sequence and structure must be the same length")
        # B3: a SHORT data.vals used to silently color only the first k
        # residues (a live bug affecting `-data_str` and saved `DataIntent`
        # documents, since neither path previously checked this). Every
        # caller of `Data`/`align_to_structure` produces full-length values,
        # so this closes the bug class without touching any existing caller.
        if data is not None and len(data.vals) != len(seq):
            raise ValueError(
                f"data has {len(data.vals)} values but the sequence has {len(seq)} residues"
            )

        self.seq = seq
        self.ss = ss
        self.color_str = color_str
        self.data = data
        self.render_type = render_type
        self.set_colors = np.zeros(len(seq))
        self.rgb_colors = [default_color for i in range(len(seq))]
        self.default_color = default_color

        if render_type is not None and data is not None:
            raise ValueError("cannot set both render_type and data for the same res")

        if render_type is not None:
            rgb_colors = []
            set_colors = np.ones(len(ss))
            if render_type == RenderType.RES_TYPE:
                rgb_colors = self.__color_by_restype()
            elif render_type == RenderType.PAIRED:
                rgb_colors = self.__color_by_paired()
            self.__add_rgb_colors(rgb_colors, set_colors)

        if data is not None:
            # Residues with NO DATA are explicitly GRAY -- not the user's default
            # fill, which would make "unprobed" indistinguishable from "styled".
            # Same for restypes deliberately ignored (G/U under DMS).
            rgb_colors = color_by_data(data, missing_color=NO_DATA_GRAY)
            set_colors = np.ones(len(ss))

            for i, e in enumerate(self.seq):
                if e in data.ignore_restype:
                    rgb_colors[i] = NO_DATA_GRAY

            self.__add_rgb_colors(rgb_colors, set_colors, override=True)

        if color_str is not None:
            rgb_colors, set_colors = self.__parse_color_str(color_str)
            self.__add_rgb_colors(rgb_colors, set_colors, override=True)

        return self.rgb_colors

    def __parse_color_str(self, color_str):
        rgb_colors = [COLORS["e"] for i in range(len(self.seq))]

        spl = color_str.split(";")
        contains_digit = any(map(str.isdigit, color_str))
        # there is a single color code for each sequence position
        if len(spl) == 1 and not contains_digit:
            if len(color_str) != len(self.seq):
                raise ValueError(
                    "there are no ; in color str thus it must match the secondary structure length"
                )
            return parse_color_single_letter_codes(color_str), np.ones(len(self.ss))

        elif not contains_digit:
            if len(spl) != len(self.ss):
                raise ValueError(
                    "no residue numbers are specified in color str, must match "
                    "secondary structure length"
                )
        set_colors = np.zeros(len(self.ss))

        # there is only one color per residue
        if len(spl) == len(self.ss):
            for i, color_code in enumerate(spl):
                rgb_colors[i] = parse_color_code(color_code)
                set_colors[i] = 1
            return rgb_colors, set_colors

        for color_code_range in spl:
            if len(color_code_range) < 2:
                continue
            num_range, color_code = color_code_range.split(":")
            rgb_color = parse_color_code(color_code)
            if len(num_range.split("-")) > 1:
                min_num, max_num = [int(x) for x in num_range.split("-")]
                if min_num > max_num:
                    raise ValueError(
                        "when supplying a range of res nums for colors smaller number "
                        + "must come first"
                    )
            else:
                min_num, max_num = int(num_range), int(num_range)

            for i in range(min_num - 1, max_num):
                if set_colors[i]:
                    raise ValueError("position {} has two colors assigned to it".format(i))
                rgb_colors[i] = rgb_color
                set_colors[i] = 1

        return rgb_colors, set_colors

    def __add_rgb_colors(self, rgb_colors, set_colors, override=False):
        for i, rgb_color in enumerate(rgb_colors):
            if not set_colors[i]:
                continue
            if self.set_colors[i] and not override:
                raise ValueError("cannot set color it would override existing color")
            else:
                self.rgb_colors[i] = rgb_color
                self.set_colors[i] = 1

    def __color_by_restype(self):
        rgb_colors = []
        for e in self.seq.upper():
            if e == "A":
                rgb_colors.append(COLORS["y"])
            elif e == "C":
                rgb_colors.append(COLORS["g"])
            elif e == "G":
                rgb_colors.append(COLORS["r"])
            elif e == "U" or e == "T":
                rgb_colors.append(COLORS["b"])
            elif e == "N":
                rgb_colors.append(COLORS["e"])
            else:
                rgb_colors.append(COLORS["m"])
        return rgb_colors

    def __color_by_paired(self):
        rgb_colors = []
        for e in self.ss:
            if e == ".":
                rgb_colors.append(COLORS["y"])
            else:
                rgb_colors.append(COLORS["b"])
        return rgb_colors


def parse_color_single_letter_codes(color_string):
    colors = []
    for e in color_string:
        colors.append(COLORS[e])
    return colors


def parse_color_code(color_code):
    if len(color_code) == 1:
        return COLORS[color_code]

    elif color_code in XKCD_RGB:
        return xkcd_color_name_to_rgb(color_code)

    else:
        raise ValueError("color_code: " + color_code + " is unknown")


def color_by_data(data, missing_color=None):
    """Per-residue RGB from `data.vals` via `data.palette`, clamped to [min, max].

    Args:
        data: A `rna_draw.data.Data` (`vals` may contain `None` for missing
            residues -- G4: a missing value is NEVER colormap-derived).
        missing_color: Fill for a `None` value; defaults to `COLORS["e"]`.

    Returns:
        One `[r, g, b]` per entry in `data.vals`.
    """
    if missing_color is None:
        missing_color = COLORS["e"]
    norm = matplotlib.colors.Normalize(vmin=data.min, vmax=data.max)
    colors = []
    for value in data.vals:
        if value is None:
            colors.append(missing_color)
            continue
        colors.append(list(data.palette(norm(value))[0:3]))
    return colors


def xkcd_color_name_to_rgb(name):
    raw_rgb = matplotlib.colors.hex2color(XKCD_RGB[name])
    return raw_rgb
