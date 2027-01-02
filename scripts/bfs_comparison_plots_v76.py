"""V76 comparison plots. Never relabel reference or V74 results as CFDX-V76.

If NASA raw data files are available, read them; otherwise use the subset of
NASA reference points transcribed from the official public TMR source. No
unmeasured CFDX Cf/Cp/profile curves are invented.
"""

import argparse
import csv
import io
import json
import math
import os
import re
import stat
import tempfile
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import itertools

import matplotlib.pyplot as plt

# Public TMR numerical rows; source URLs in V76 report.
CF_EXP = np.array(
    [
        [-3.956, 0.00288, 0.000202],
        [-1.804, 0.00285, 0.000171],
        [-0.804, 0.00311, 0.000311],
        [0.484, 0.00009, 0.000014],
        [1.804, -0.00011, 0.000019],
        [2.804, -0.00052, 0.000109],
        [3.804, -0.00102, 0.000163],
        [4.804, -0.00082, 0.000123],
        [5.882, -0.00022, 0.000062],
        [7.09, 0.00045, 0.000167],
        [7.978, 0.00102, 0.000122],
        [9.196, 0.00118, 0.000106],
        [11.196, 0.00154, 0.000123],
        [13.196, 0.00173, 0.000121],
        [16.196, 0.00191, 0.000134],
        [20.196, 0.00202, 0.000141],
        [24.136, 0.00204, 0.000143],
        [28.13, 0.00205, 0.000205],
        [32.196, 0.00212, 0.000148],
        [35.994, 0.00230, 0.000184],
    ]
)
CP_EXP_BOTTOM = np.array(
    [
        [-8.5, -0.1102],
        [-6.5, -0.1141],
        [-4.5, -0.1189],
        [-2.5, -0.1372],
        [-0.5, -0.1613],
        [0.5, -0.1777],
        [1, -0.1806],
        [2, -0.1883],
        [3, -0.1903],
        [3.5, -0.1806],
        [4, -0.1565],
        [4.5, -0.1064],
        [5, -0.0659],
        [5.5, -0.0359],
        [6, -0.0012],
        [6.5, 0.0162],
        [7, 0.0248],
        [8, 0.0374],
        [9, 0.0394],
        [11, 0.0336],
        [13, 0.0268],
        [15, 0.0201],
        [17, 0.0162],
        [19.5, 0.0144],
        [21.5, 0.0105],
        [23.5, 0.0086],
        [25.5, 0.0086],
        [27.5, 0.0077],
        [29.5, 0.0077],
        [31.5, 0.0058],
        [33.5, 0.0019],
        [35.5, 0.0048],
        [37.5, 0.0],
    ]
)
CP_EXP_TOP = np.array(
    [
        [-5, -0.1054],
        [3, -0.0727],
        [5, -0.0630],
        [7, -0.0543],
        [9, -0.0331],
        [11, -0.0148],
        [13, -0.0023],
        [15, -0.0003],
        [17, 0.0065],
        [19, 0.0075],
        [21, 0.0075],
        [23, 0.0066],
        [25, 0.0095],
        [27, 0.0076],
        [29, 0.0067],
        [31, 0.0048],
        [33, 0.0019],
        [35, 0.0038],
        [37, -0.0010],
    ]
)
# Sparse, original TMR CFL3D SSTm rows; not interpolated or digitized from an image.
CF_NASA = np.array(
    [
        [-4.011669922, 0.002944703447],
        [-1.013258934, 0.003105584066],
        [-0.1043625772, 0.003420332447],
        [0.02083333395, -0.000004398731107],
        [0.5, 0.00002829045116],
        [1, 0.00005834708645],
        [1.333333373, 0.000003125300054],
        [1.354166627, -0.00000935728076],
        [2, -0.0005134993116],
        [2.8125, -0.001058889669],
        [3, -0.001162969973],
        [3.5, -0.001370295533],
        [3.958333254, -0.001435520942],
        [4, -0.001434600912],
        [4.5, -0.001335233916],
        [4.8125, -0.001198932994],
        [5.25, -0.0009376115049],
        [5.75, -0.0005808479036],
        [6, -0.0003943655174],
        [6.5, -0.00003034047404],
        [6.541666508, -0.000001252024276],
        [6.5625, 0.00001319786043],
        [7, 0.0003000584256],
        [7.5, 0.0005834890762],
        [8.331223488, 0.0009460118599],
        [9.949404716, 0.001359018148],
        [10.03099632, 0.001372555620],
        [12.03322983, 0.001592228538],
        [14.00928783, 0.001697744941],
        [16.25933647, 0.00176689832],
        [19.80643654, 0.001832234906],
        [24.21634293, 0.001884140540],
        [28.57291985, 0.001924597891],
        [32.10914230, 0.001953530591],
        [39.82146835, 0.001987882191],
    ]
)
CP_NASA = np.array(
    [
        [0.5, -0.1961686313],
        [1.0625, -0.1969980896],
        [2, -0.2071116269],
        [3, -0.2002431452],
        [3.5, -0.1836685240],
        [4, -0.1579189003],
        [4.5, -0.1258537471],
        [5, -0.09196963906],
        [5.5, -0.06041380763],
        [6, -0.03384926915],
        [6.5, -0.01328012161],
        [7, 0.001533718547],
        [7.5, 0.01150176115],
        [8.0, 0.01860311814],
        [9.031744003, 0.02333978005],
        [10.03099632, 0.02300504036],
        [11.04629993, 0.02067676373],
        [12.03322983, 0.01791188307],
        [13.12444782, 0.01497969218],
        [14.00928783, 0.01289150305],
        [16.25933647, 0.008889706805],
        [20.28434181, 0.005098911002],
        [24.87245369, 0.003199906787],
        [30.27099419, 0.001962991199],
        [37.39556503, 0.0003113465209],
    ]
)

V74 = {
    "stage": ["V72 depart", "Cycle 1 (prive)", "Cycle 2 (rejete)"],
    "mass": [6.248570238841e-4, 5.892457607501e-4, 5.556022008498e-4],
    "merit": [0.161860259313, 0.159609481254, 0.157455190171],
    "Ux": [0.058069822590, 0.058125430507, 0.059430025465],
    "Uy": [0.161860259313, 0.159609481254, 0.157455190171],
    "cont": [5.969124869765e-4, 5.628938125771e-4, 5.307548427916e-4],
    "k": [2.067910319789e-5, 1.647446007467e-5, 1.945520861587e-5],
    "omega": [1.925824272711e-5, 1.445226163835e-5, 1.720517970796e-5],
    "phi3": [3.428729133897e-4, 3.184483145399e-4, 2.954926949845e-4],
    "rAU0": [1296.438930927, 1297.942792364, 1299.567376136],
    "rAU12": [524.387175709, 526.250674196, 528.012739907],
    "nut0": [0.009027956139, 0.008999536084, 0.008971112137],
    "nut12": [0.006236538530, 0.006238132536, 0.006238802029],
}


_MAX_CURVE_BYTES = 64 * 1024**2
_MAX_LOG_BYTES = 2 * 1024**3
_STRICT_FLOAT = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
)
_STRICT_TECPLOT_FLOAT = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?$"
)
_STRICT_INT = re.compile(r"^[+-]?[0-9]+$")


def _read_regular_text(path, max_bytes, label):
    """Read one bounded regular non-symlink file as UTF-8 text."""
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(
            f"missing, unreadable or symlink {label} (regular file required): {path}"
        ) from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{label} is not a regular file: {path}")
        if info.st_size > max_bytes:
            raise ValueError(f"{label} exceeds the size cap: {path}")
        with os.fdopen(fd, "rb") as stream:
            fd = None
            payload = stream.read(max_bytes + 1)
    finally:
        if fd is not None:
            os.close(fd)
    if len(payload) > max_bytes:
        raise ValueError(f"{label} exceeds the size cap: {path}")
    try:
        return payload.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} is not UTF-8 text: {path}") from exc


def _strict_float(value, label):
    if not isinstance(value, str) or not _STRICT_FLOAT.match(value):
        raise ValueError(f"nonfinite or malformed {label}: {value!r}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"nonfinite {label}: {value!r}")
    return result


def _strict_nonnegative_int(value, label):
    if not isinstance(value, str) or not _STRICT_INT.match(value):
        raise ValueError(f"malformed integer {label}: {value!r}")
    result = int(value)
    if result < 0:
        raise ValueError(f"{label} must be nonnegative: {value!r}")
    return result


def _validate_curve(points, cols, label, min_points=4):
    """Return a finite float curve with strictly increasing abscissae."""
    try:
        array = np.asarray(points, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} is not a numeric curve") from exc
    if array.ndim != 2 or array.shape[1] != cols or array.shape[0] < min_points:
        raise ValueError(
            f"{label} must have at least {min_points} rows and {cols} columns"
        )
    if not np.isfinite(array).all():
        raise ValueError(f"{label} contains nonfinite values")
    if not (np.diff(array[:, 0]) > 0).all():
        raise ValueError(f"{label} abscissae must be strictly increasing")
    return array


def _check_output_dir(out):
    out = Path(out)
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    out.mkdir(parents=True, exist_ok=True)
    if not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    return out


def _check_output_target(target):
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists() and not target.is_file():
        raise ValueError(f"output is not a regular file: {target}")


def _save_figure(fig, out, name):
    target = Path(out) / name
    try:
        _check_output_target(target)
        fig.savefig(target, dpi=180)
    finally:
        plt.close(fig)


def _write_metrics(out, values):
    target = Path(out) / "metrics_v76.json"
    _check_output_target(target)
    payload = json.dumps(values, indent=2, allow_nan=False) + "\n"
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise
    return payload


def load_tecplot(path, cols):
    """Parse a Tecplot ASCII file strictly; malformed data rows are errors.

    A missing file returns {} so callers can apply their documented sparse
    fallback. A present file must contain only known header lines and data
    rows of exactly ``cols`` finite numbers: silently dropping or truncating
    a row would credit a corrupted reference curve as NASA data.
    """
    if not isinstance(cols, int) or isinstance(cols, bool) or cols < 2:
        raise ValueError("tecplot column count must be an integer >= 2")
    if path is None or not os.path.lexists(path):
        return {}
    text = _read_regular_text(path, _MAX_CURVE_BYTES, "tecplot file")
    zones = {}
    current = None
    unnamed = 0
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        lower = stripped.lower()
        if lower.startswith("zone") and (len(lower) == 4 or lower[4] in " \t,="):
            if current is not None and not zones[current]:
                raise ValueError(f"empty tecplot zone {current!r} in {path}")
            found = re.search(r'"([^"]+)"', stripped)
            if found:
                current = found.group(1)
                if current in zones:
                    raise ValueError(f"duplicate tecplot zone {current!r} in {path}")
            else:
                unnamed += 1
                current = f"zone{unnamed}"
                while current in zones:
                    unnamed += 1
                    current = f"zone{unnamed}"
            zones[current] = []
            continue
        if (
            lower.startswith(("variables", "title", "text"))
            or re.match(r"^[A-Za-z][A-Za-z0-9_]*\s*=", stripped)
            or stripped.startswith('"')
        ):
            continue
        tokens = stripped.replace(",", " ").split()
        if len(tokens) != cols or any(
            not _STRICT_TECPLOT_FLOAT.match(token) for token in tokens
        ):
            raise ValueError(
                f"malformed tecplot data row (expected {cols} columns) "
                f"in {path}: {stripped!r}"
            )
        values = [float(token.replace("D", "E").replace("d", "E")) for token in tokens]
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"nonfinite tecplot data row in {path}: {stripped!r}")
        if current is None:
            current = "default"
            zones[current] = []
        zones[current].append(values)
    if current is not None and not zones[current]:
        raise ValueError(f"empty tecplot zone {current!r} in {path}")
    if not zones:
        raise ValueError(f"tecplot file contains no data rows: {path}")
    return {name: np.array(rows) for name, rows in zones.items()}


def bzero(points, near=(3.0, 12.0)):
    """First negative-to-nonnegative zero crossing inside ``near``."""
    try:
        low, high = float(near[0]), float(near[1])
    except (TypeError, ValueError, IndexError) as exc:
        raise ValueError("bzero window must be a finite increasing pair") from exc
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError("bzero window must be a finite increasing pair")
    array = _validate_curve(points, 2, "zero-crossing curve", min_points=2)
    window = array[(array[:, 0] >= low) & (array[:, 0] <= high)]
    for a, b in itertools.pairwise(window):
        if a[1] == 0.0:
            return float(a[0])
        if a[1] < 0.0 and b[1] >= 0.0:
            return float(a[0] - a[1] * (b[0] - a[0]) / (b[1] - a[1]))
    if len(window) and window[-1, 1] == 0.0:
        return float(window[-1, 0])
    return None


def plot_bfs(out, cf_e, cf_m, cp_e, cp_m):
    out = _check_output_dir(out)
    cf_e = _validate_curve(cf_e, 3, "experimental Cf curve")
    cf_m = _validate_curve(cf_m, 2, "NASA Cf curve")
    cp_e = _validate_curve(cp_e, 2, "experimental Cp curve")
    cp_m = _validate_curve(cp_m, 2, "NASA Cp curve")
    if not (cf_e[:, 2] > 0).all():
        raise ValueError("experimental Cf uncertainties must be positive")
    if cf_e[:, 1].min() >= 0 or cf_m[:, 1].min() >= 0:
        raise ValueError("reference Cf curves must contain a negative minimum")
    for station in (5.0, 6.5):
        if not (cp_e[0, 0] <= station <= cp_e[-1, 0]):
            raise ValueError("experimental Cp curve does not cover Cp metrics")
        if not (cp_m[0, 0] <= station <= cp_m[-1, 0]):
            raise ValueError("NASA Cp curve does not cover Cp metrics")
    exp_reat = bzero(cf_e[:, 0:2])
    model_reat = bzero(cf_m)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.errorbar(
        cf_e[:, 0],
        cf_e[:, 1] * 1000,
        yerr=cf_e[:, 2] * 1000,
        fmt="o",
        ms=4,
        capsize=2,
        label="Driver-Seegmiller (NASA exp., avec erreurs)",
    )
    ax.plot(
        cf_m[:, 0],
        cf_m[:, 1] * 1000,
        "-s",
        ms=2,
        lw=1.5,
        label="NASA CFL3D SSTm (points officiels echantillonnes)",
    )
    ax.axhline(0, color="gray", lw=0.8)
    ax.axvspan(6.16, 6.36, alpha=0.13, label="x_r/H exp. 6.26 +/- 0.10")
    if model_reat is not None:
        ax.axvline(
            model_reat, ls="--", alpha=0.8, label=f"CFL3D x_r/H={model_reat:.3f}"
        )
    ax.set(
        xlabel="x/H",
        ylabel="1000 x Cf",
        title="BFS - frottement parietal NASA SSTm vs experience",
        xlim=(-5, 32),
    )
    ax.grid(alpha=0.2)
    ax.legend(fontsize=8)
    fig.tight_layout()
    _save_figure(fig, out, "01_cf_reference.png")
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(cp_e[:, 0], cp_e[:, 1], "o", label="Experience Cp paroi inferieure")
    ax.plot(cp_m[:, 0], cp_m[:, 1], "-s", ms=2, label="NASA CFL3D SSTm echantillonne")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set(
        xlabel="x/H",
        ylabel="Cp (decale, zero vers x/H=40)",
        title="BFS - recuperation de pression pres du recollement",
        xlim=(-1, 30),
    )
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    _save_figure(fig, out, "02_cp_reference.png")
    fig, ax = plt.subplots(figsize=(10, 4.7))
    ax.plot(
        CP_EXP_BOTTOM[:, 0],
        CP_EXP_BOTTOM[:, 1],
        "-o",
        ms=3,
        label="Cp experimental paroi inferieure",
    )
    ax.plot(
        CP_EXP_TOP[:, 0],
        CP_EXP_TOP[:, 1],
        "-s",
        ms=3,
        label="Cp experimental paroi superieure",
    )
    ax.axhline(0, color="gray", lw=0.8)
    ax.set(
        xlabel="x/H",
        ylabel="Cp decale",
        xlim=(-5, 38),
        title="Driver-Seegmiller - pression sur parois inferieure et superieure",
    )
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    _save_figure(fig, out, "12_exp_cp_top_bottom.png")
    fig, ax = plt.subplots(figsize=(10, 4.7))
    inside = (cf_e[:, 0] >= cf_m[:, 0].min()) & (cf_e[:, 0] <= cf_m[:, 0].max())
    diff = np.interp(cf_e[inside, 0], cf_m[:, 0], cf_m[:, 1]) - cf_e[inside, 1]
    ax.errorbar(
        cf_e[inside, 0],
        diff * 1e3,
        yerr=cf_e[inside, 2] * 1e3,
        fmt="o-",
        capsize=2,
        label="CFL3D SSTm - experience",
    )
    ax.axhline(0, color="black", lw=0.8)
    ax.set(
        xlabel="x/H",
        ylabel="1000 x (Cf_SSTm - Cf_exp)",
        title="Ecart Cf au point de mesure (interpolation lineaire CFL3D)",
        xlim=(-4, 30),
    )
    ax.grid(alpha=0.25)
    fig.tight_layout()
    _save_figure(fig, out, "03_delta_cf_reference.png")
    fig, ax = plt.subplots(figsize=(10, 4.7))
    inside = (cp_e[:, 0] >= cp_m[:, 0].min()) & (cp_e[:, 0] <= cp_m[:, 0].max())
    diff = np.interp(cp_e[inside, 0], cp_m[:, 0], cp_m[:, 1]) - cp_e[inside, 1]
    ax.plot(cp_e[inside, 0], diff, "o-")
    ax.axhline(0, color="black", lw=0.8)
    ax.set(
        xlabel="x/H",
        ylabel="Delta Cp (CFL3D - exp)",
        title="Ecart de recuperation Cp a stations experimentales",
        xlim=(0, 30),
    )
    ax.grid(alpha=0.25)
    fig.tight_layout()
    _save_figure(fig, out, "04_delta_cp_reference.png")
    fig, ax = plt.subplots(figsize=(10, 5.2))
    keys = ["Ux", "Uy", "cont", "k", "omega"]
    x = np.arange(3)
    for name in keys:
        ax.plot(x, V74[name], "-o", label=name)
    ax.set_yscale("log")
    ax.axvspan(1.5, 2.5, alpha=0.13, label="cycle 2 rejete")
    ax.set_xticks(x, V74["stage"])
    ax.set(
        ylabel="residu V74 normalise (echelles communes)",
        title="CFDX BFS152 - six-groupes physiques: valeurs V74 documentees",
    )
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    _save_figure(fig, out, "05_v74_residus.png")
    fig, ax = plt.subplots(figsize=(10, 5.2))
    keys = ["mass", "merit", "Ux", "Uy", "cont", "k", "omega"]
    for name in keys:
        y = np.array(V74[name])
        ax.plot(np.arange(3), y / y[0], "-o", label=name)
    ax.axhline(1, color="gray", ls="--", lw=0.7)
    ax.axvspan(1.5, 2.5, alpha=0.13)
    ax.set_xticks(np.arange(3), V74["stage"])
    ax.set(
        ylabel="rapport a l'etat V72 (=1)",
        title="CFDX BFS152 - echanges de contraction / croissance",
    )
    ax.grid(alpha=0.2)
    ax.legend(ncol=4, fontsize=8)
    fig.tight_layout()
    _save_figure(fig, out, "06_v74_ratios.png")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, keys, title in [
        (axes[0], ["phi3", "rAU0", "rAU12"], "Flux face 3 et rAU"),
        (axes[1], ["nut0", "nut12"], "Viscosites turbulentes"),
    ]:
        for name in keys:
            values = np.array(V74[name])
            ax.plot([0, 1, 2], values / values[0], "-o", label=name)
        ax.axhline(1, color="gray", ls="--", lw=0.6)
        ax.axvspan(1.5, 2.5, alpha=0.12)
        ax.set_xticks([0, 1, 2], ["depart", "cycle 1", "cycle 2"])
        ax.set(ylabel="valeur relative au depart", title=title)
        ax.legend()
        ax.grid(alpha=0.2)
    fig.suptitle("CFDX V74 - coefficients changes a chaque co-iteration")
    fig.tight_layout()
    _save_figure(fig, out, "07_v74_face3_coefficients.png")
    fig, ax = plt.subplots(figsize=(10, 4.7))
    nums = [0, 1, 11, 22]
    labels = ["y+ <= 1", "1 < y+ < 30", "30 <= y+ <= 300", "y+ > 300"]
    ax.bar(labels, nums)
    ax.set(
        ylabel="Nombre de faces (N=34)",
        ylim=(0, 25),
        title="CFDX BFS152 - regimes de paroi estimes V74 (solution non convergee)",
    )
    for i, xv in enumerate(nums):
        ax.text(i, xv + 0.6, str(xv), ha="center")
    ax.tick_params(axis="x", labelrotation=15)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    _save_figure(fig, out, "08_v74_yplus_bins.png")
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.errorbar(
        [0],
        [6.26],
        yerr=[0.1],
        fmt="o",
        capsize=5,
        label="Experience Driver-Seegmiller",
    )
    if model_reat is not None:
        ax.scatter([1], [model_reat], s=60, label="NASA CFL3D SSTm (Cf, interpolation)")
    ax.set_xticks([0, 1], ["Experience", "NASA SSTm"])
    ax.set(
        ylabel="x_r/H", ylim=(5.9, 6.9), title="Position de recollement - methode Cf=0"
    )
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    _save_figure(fig, out, "09_reattachement.png")
    return {
        "cf_exp_zero_linear": exp_reat,
        "cf_cfl3d_sstm_zero_linear": model_reat,
        "reattachment_nasa_minus_exp": (
            model_reat - exp_reat
            if model_reat is not None and exp_reat is not None
            else None
        ),
        "cf_exp_min": float(cf_e[:, 1].min()),
        "cf_sstm_sample_min": float(cf_m[:, 1].min()),
        "cf_sstm_min_vs_exp_percent": 100
        * (abs(cf_m[:, 1].min()) / abs(cf_e[:, 1].min()) - 1),
        "cp_error_at_6_5": float(
            np.interp(6.5, cp_m[:, 0], cp_m[:, 1])
            - np.interp(6.5, cp_e[:, 0], cp_e[:, 1])
        ),
        "cp_error_at_5": float(
            np.interp(5, cp_m[:, 0], cp_m[:, 1]) - np.interp(5, cp_e[:, 0], cp_e[:, 1])
        ),
        "reference_only": True,
        "generated_plots": [
            "01_cf_reference.png",
            "02_cp_reference.png",
            "12_exp_cp_top_bottom.png",
            "03_delta_cf_reference.png",
            "04_delta_cp_reference.png",
            "05_v74_residus.png",
            "06_v74_ratios.png",
            "07_v74_face3_coefficients.png",
            "08_v74_yplus_bins.png",
            "09_reattachement.png",
        ],
    }


def plot_experimental_nearwall(out):
    """Experimental profiles only; never present them as CFDX or NASA SSTm."""
    data_file = (
        Path(__file__).resolve().parents[1]
        / "data"
        / "nasa_tmr_profiles_exp_nearwall_v76.csv"
    )
    out = _check_output_dir(out)
    text = _read_regular_text(data_file, _MAX_CURVE_BYTES, "nearwall transcription")
    rows = list(csv.reader(io.StringIO(text)))
    if not rows or rows[0] != ["xH", "yH", "uUref", "uv_times1000"]:
        raise ValueError("V76 nearwall transcription header is invalid")
    records = []
    for row in rows[1:]:
        if len(row) != 4:
            raise ValueError("V76 incomplete nearwall transcription")
        records.append([_strict_float(value, "nearwall value") for value in row])
    if len(records) != 52:
        raise ValueError("V76 incomplete nearwall transcription")
    measured = np.array(
        [tuple(record) for record in records],
        dtype=[
            ("xH", float),
            ("yH", float),
            ("uUref", float),
            ("uv_times1000", float),
        ],
    )
    for station in (1, 4, 6, 10):
        selected = measured[measured["xH"] == station]
        if len(selected) != 13 or not (np.diff(selected["yH"]) > 0).all():
            raise ValueError("V76 incomplete nearwall transcription")
    plots = []
    for ycol, label, title, name in [
        (
            "uUref",
            "u / Uref",
            "Driver-Seegmiller - profils de vitesse pres de la marche",
            "10_experimental_nearwall_u.png",
        ),
        (
            "uv_times1000",
            "1000 x u'v' / Uref^2",
            "Driver-Seegmiller - contraintes de Reynolds pres de la marche",
            "11_experimental_nearwall_uv.png",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(8.5, 5))
        for station in (1, 4, 6, 10):
            a = measured[measured["xH"] == station]
            ax.plot(a[ycol], a["yH"], "-o", ms=3, label=f"x/H={station}")
        ax.axvline(0, color="gray", lw=0.8)
        ax.set(xlabel=label, ylabel="y/H", title=title, ylim=(0, 1.25))
        ax.grid(alpha=0.2)
        ax.legend()
        fig.tight_layout()
        _save_figure(fig, out, name)
        plots.append(name)
    return plots


def load_code_curve_csv(path, kind):
    """Read REAL converged CFDX/OpenFOAM Cf/Cp samples; no normalization guesses."""
    if kind not in ("cf", "cp"):
        raise ValueError("unknown comparison curve type")
    text = _read_regular_text(path, _MAX_CURVE_BYTES, "external CFD curve")
    rows = [row for row in csv.reader(io.StringIO(text)) if row]
    if not rows or sorted(rows[0]) != sorted(["x_over_h", kind]):
        raise ValueError(f"{path}: expected exactly x_over_h,{kind}")
    x_index = rows[0].index("x_over_h")
    value_index = rows[0].index(kind)
    parsed = []
    for row in rows[1:]:
        if len(row) != 2:
            raise ValueError(f"{path}: external CFD curve rows must have 2 fields")
        parsed.append(
            [
                _strict_float(row[x_index].strip(), "external CFD x_over_h"),
                _strict_float(row[value_index].strip(), f"external CFD {kind}"),
            ]
        )
    return _validate_curve(parsed, 2, "external CFD curve")


def plot_code_curves(out, args):
    """Compare only externally supplied converged curves with the same scales."""
    records = []
    seen_paths = set()
    for label, kw in [("CFDX", "cfdx"), ("OpenFOAM", "openfoam")]:
        for kind in ("cf", "cp"):
            path = getattr(args, f"{kw}_{kind}")
            if path:
                resolved = Path(path).resolve()
                if resolved in seen_paths:
                    raise ValueError(
                        "the same curve file must not be credited to two codes"
                    )
                seen_paths.add(resolved)
                records.append((label, kind, path, load_code_curve_csv(path, kind)))
    if not records:
        return {}
    out = _check_output_dir(out)
    # Validate every overlap before writing any figure, so a rejected curve
    # cannot leave a partial comparison credited on disk.
    references = {"cf": CF_EXP[:, :2], "cp": CP_EXP_BOTTOM}
    for _label, kind, _path, curve in records:
        exp = references[kind]
        mask = (exp[:, 0] >= curve[0, 0]) & (exp[:, 0] <= curve[-1, 0])
        if mask.sum() < 2:
            raise ValueError("external curve does not overlap >=2 measurements")
    data = {}
    generated = []
    for kind, exp, nasa, file in (
        ("cf", CF_EXP[:, :2], CF_NASA, "13_cf_multicode.png"),
        ("cp", CP_EXP_BOTTOM, CP_NASA, "14_cp_multicode.png"),
    ):
        series = [v for v in records if v[1] == kind]
        if not series:
            continue
        fig, ax = plt.subplots(figsize=(10, 5.2))
        multiplier = 1000 if kind == "cf" else 1
        ax.plot(exp[:, 0], exp[:, 1] * multiplier, "o", ms=4, label="Experience")
        ax.plot(nasa[:, 0], nasa[:, 1] * multiplier, "-", label="NASA CFL3D SSTm")
        for label, _, path, curve in series:
            ax.plot(curve[:, 0], curve[:, 1] * multiplier, "-", lw=2, label=label)
            mask = (exp[:, 0] >= curve[0, 0]) & (exp[:, 0] <= curve[-1, 0])
            err = np.interp(exp[mask, 0], curve[:, 0], curve[:, 1]) - exp[mask, 1]
            if not np.isfinite(err).all():
                plt.close(fig)
                raise ValueError("external curve error metrics are nonfinite")
            scale = float(np.max(np.abs(err)))
            rmse = scale * float(np.sqrt(np.mean((err / scale) ** 2))) if scale else 0.0
            info = {
                "path": str(path),
                "measured_stations": int(mask.sum()),
                "rmse_on_measured_stations": rmse,
                "max_abs_error": scale,
            }
            if kind == "cf":
                info["zero_crossing_x_over_h"] = bzero(curve)
            data[f"{label.lower()}_{kind}"] = info
        ax.axhline(0, color="gray", lw=0.8)
        ax.set(
            xlabel="x/H",
            ylabel="1000 x Cf" if kind == "cf" else "Cp (shifted)",
            title=f"BFS: {kind.upper()} NASA vs experience et courbes fournies",
        )
        ax.legend()
        ax.grid(alpha=0.2)
        fig.tight_layout()
        _save_figure(fig, out, file)
        generated.append(file)
    return {"user_supplied_comparison_plots": generated, "user_supplied_metrics": data}


_BUDGET_TERMS = ("convection", "diffusion", "production", "destruction", "cross")
_BUDGET_KNOWN_KEYS = {
    "iteration",
    "retry",
    "cycle",
    "cell",
    "equation",
    "raw_before",
    "raw_after",
    "raw_delta",
    "terms_delta_sum",
    "closure_error",
    "largest_abs_delta",
    "k_before",
    "k_after",
    "omega_before",
    "omega_after",
    "nut_before",
    "nut_after",
    "rAUx_before",
    "rAUx_after",
    "phi3_before",
    "phi3_after",
    "normalized_before",
    "normalized_after",
    "trace_selected",
    "independently_closed",
    "limiter_branches_captured",
    "private_trial",
    "committed",
    "qualified",
} | {
    f"{term}_{suffix}"
    for term in _BUDGET_TERMS
    for suffix in ("before", "after", "delta")
}
_BUDGET_FLAGS = {
    "committed": "0",
    "qualified": "0",
    "private_trial": "1",
    "independently_closed": "1",
    "limiter_branches_captured": "0",
}


def parse_budgets(log):
    """Read ``log`` once (bounded, regular, non-symlink) and parse it."""
    return parse_budgets_text(_read_regular_text(log, _MAX_LOG_BYTES, "V75 budget log"))


def parse_budgets_text(text):
    """Parse V75 budget rows under the exact producer key contract.

    The native producer (steady_incompressible_solver.h) emits only the keys
    in ``_BUDGET_KNOWN_KEYS``, for cells 0 and 12, with ``committed=0`` and
    ``qualified=0``. Unknown keys, garbage tokens, nonfinite state pairs or
    term states contradicting their delta are fabricated evidence. Taking
    the text lets a caller hash and audit one single snapshot of a log.
    """
    entries = []
    for line in text.splitlines():
        if line.startswith("BFS_SST_BUDGET_V75") and not line.startswith(
            "BFS_SST_BUDGET_V75 "
        ):
            raise ValueError("malformed V75 budget row prefix")
        if not line.startswith("BFS_SST_BUDGET_V75 "):
            continue
        d = {}
        for kv in line.split()[1:]:
            if "=" not in kv:
                raise ValueError(f"malformed V75 budget token: {kv!r}")
            k, v = kv.split("=", 1)
            if not k or not v:
                raise ValueError(f"malformed V75 budget token: {kv!r}")
            if k in d:
                raise ValueError("duplicated V75 key")
            if k not in _BUDGET_KNOWN_KEYS:
                raise ValueError(f"unknown V75 budget key: {k}")
            d[k] = v
        mandatory = [
            "iteration",
            "retry",
            "cycle",
            "cell",
            "equation",
            "trace_selected",
            "committed",
            "convection_delta",
            "diffusion_delta",
            "production_delta",
            "destruction_delta",
            "cross_delta",
            "terms_delta_sum",
            "raw_delta",
            "closure_error",
        ]
        if any(k not in d for k in mandatory):
            raise ValueError("incomplete V75 budget row")
        for flag, expected in _BUDGET_FLAGS.items():
            if flag in d and d[flag] != expected:
                if flag == "committed":
                    raise ValueError("V75 fabricated commit")
                raise ValueError(f"V75 fabricated {flag} claim: {flag}={d[flag]}")
        if d["trace_selected"] not in ("0", "1"):
            raise ValueError("invalid private selection")
        if d["equation"] not in ["k", "omega"]:
            raise ValueError("unknown SST variable")
        iteration = _strict_nonnegative_int(d["iteration"], "V75 iteration")
        retry = _strict_nonnegative_int(d["retry"], "V75 retry")
        cycle = _strict_nonnegative_int(d["cycle"], "V75 cycle")
        cell = _strict_nonnegative_int(d["cell"], "V75 cell")
        if cell not in (0, 12):
            raise ValueError("V75 budget cell must be 0 or 12 (producer contract)")
        numeric = {
            k: _strict_float(v, f"V75 {k}")
            for k, v in d.items()
            if k
            not in (
                "iteration",
                "retry",
                "cycle",
                "cell",
                "equation",
                "trace_selected",
                *_BUDGET_FLAGS,
            )
        }
        vals = np.array([numeric[f"{term}_delta"] for term in _BUDGET_TERMS])
        raw = numeric["raw_delta"]
        signed_sum = float(sum(vals))
        reported_sum = numeric["terms_delta_sum"]
        reported_closure = numeric["closure_error"]
        eps = 1e-12 + 1e-8 * max(abs(raw), float(sum(abs(vals))))
        if abs(signed_sum - raw) > eps:
            raise ValueError("V75 budget nonconservative")
        if (
            abs(reported_sum - signed_sum) > eps
            or abs(reported_closure - (signed_sum - raw)) > eps
        ):
            raise ValueError("V75 budget certificate inconsistent")
        if "largest_abs_delta" in numeric:
            largest = float(np.max(np.abs(vals)))
            if abs(numeric["largest_abs_delta"] - largest) > eps:
                raise ValueError("V75 largest_abs_delta inconsistent with terms")
        for stem, delta in [("raw", raw)] + [
            (term, numeric[f"{term}_delta"]) for term in _BUDGET_TERMS
        ]:
            before_key, after_key = f"{stem}_before", f"{stem}_after"
            if (before_key in numeric) != (after_key in numeric):
                raise ValueError(f"V75 {stem} state pair is incomplete")
            if before_key in numeric:
                before, after = numeric[before_key], numeric[after_key]
                pair_eps = 1e-12 + 1e-8 * max(abs(before), abs(after), abs(delta))
                if abs((after - before) - delta) > pair_eps:
                    if stem == "raw":
                        raise ValueError("V75 reassembled residual delta inconsistent")
                    raise ValueError(f"V75 {stem} reassembled state delta inconsistent")
        for stem in ("k", "omega", "nut", "rAUx", "phi3", "normalized"):
            if (f"{stem}_before" in numeric) != (f"{stem}_after" in numeric):
                raise ValueError(f"V75 {stem} state pair is incomplete")
        entries.append((iteration, retry, cycle, cell, d["equation"], vals, raw))
    if not entries:
        raise ValueError("no V75 data in log")
    unique = {(x[0], x[1], x[2], x[3], x[4]) for x in entries}
    if len(unique) != len(entries):
        raise ValueError("duplicate V75 budget")
    return entries


def plot_budgets(out, entries):
    named = ["Convection", "Diffusion", "Production", "Destruction", "Cross-diff."]
    # Validate everything before writing, so duplicates or malformed entries
    # cannot overwrite a figure or leave a partial set credited.
    seen = set()
    for iteration, retry, cycle, cell, eq, terms, raw in entries:
        for value, label in (
            (iteration, "iteration"),
            (retry, "retry"),
            (cycle, "cycle"),
            (cell, "cell"),
        ):
            if not isinstance(value, int) or isinstance(value, bool) or value < 0:
                raise ValueError(f"budget {label} must be a nonnegative integer")
        if eq not in ("k", "omega"):
            raise ValueError("unknown SST variable")
        terms_array = np.asarray(terms, dtype=float)
        if (
            terms_array.shape != (5,)
            or not np.isfinite(terms_array).all()
            or not math.isfinite(raw)
        ):
            raise ValueError("nonfinite V75 budget terms")
        key = (iteration, retry, cycle, cell, eq)
        if key in seen:
            raise ValueError("duplicate V75 budget")
        seen.add(key)
    out = _check_output_dir(out)
    images = []
    for iteration, retry, cycle, cell, eq, terms, raw in entries:
        fig, ax = plt.subplots(figsize=(9.5, 4.5))
        ax.barh(named, terms)
        ax.axvline(0, color="gray", lw=0.9)
        ax.set(
            xlabel="Delta contribution signed to physical residual",
            title=f"V75 SST budget: iteration {iteration}, retry {retry}, cycle {cycle}, cell {cell}, {eq}",
        )
        ax.text(
            0.99,
            0.03,
            f"Sum={sum(terms):.4e}; Delta R={raw:.4e}",
            transform=ax.transAxes,
            ha="right",
            fontsize=9,
        )
        ax.grid(axis="x", alpha=0.2)
        fig.tight_layout()
        name = f"10_budget_it{iteration}_retry{retry}_cycle{cycle}_c{cell}_{eq}.png"
        _save_figure(fig, out, name)
        images.append(name)
    return images


def _profile_stations(zones, label):
    """Index profile zones by their exact declared x/H station."""
    stations = {}
    for name, values in zones.items():
        found = re.search(r"x/H\s*=\s*(-?[0-9]+(?:\.[0-9]+)?)(?![0-9.])", name)
        if not found:
            raise ValueError(f"{label} profile zone has no x/H station: {name!r}")
        station = float(found.group(1))
        if station in stations:
            raise ValueError(f"duplicate {label} profile station x/H={station:g}")
        if values.ndim != 2 or values.shape[0] < 2:
            raise ValueError(f"{label} profile station x/H={station:g} is truncated")
        if not (np.diff(values[:, 1]) > 0).all():
            raise ValueError(
                f"{label} profile y/H must increase strictly at x/H={station:g}"
            )
        stations[station] = values
    missing = [station for station in (1, 4, 6, 10) if station not in stations]
    if missing:
        raise ValueError(f"{label} profile stations missing: {missing}")
    return stations


def profile_plots(out, nasa_dir):
    # First user must provide raw TMR files; no synthetic velocity/RSS data.
    if not nasa_dir:
        return []
    root = Path(nasa_dir)
    names = (
        "profiles.exp.dat",
        "backstep_cfl3d_vel_sst.dat",
        "backstep_cfl3d_uv_sst.dat",
    )
    present = [os.path.lexists(root / name) for name in names]
    if not any(present):
        return []
    if not all(present):
        raise ValueError("NASA profile files are incomplete (all three required)")
    experimental = _profile_stations(load_tecplot(root / names[0], 11), "experimental")
    velocity = _profile_stations(load_tecplot(root / names[1], 3), "NASA velocity")
    shear = _profile_stations(load_tecplot(root / names[2], 3), "NASA shear")
    out = _check_output_dir(out)
    result = []
    for quantity, model, ecol, mcol, label in [
        ("u", velocity, 2, 2, "u/Uref"),
        ("uv", shear, 6, 2, "1000 x u'v'/Uref^2 (CHECK scaling)"),
    ]:
        for station in (1, 4, 6, 10):
            ex, mod = experimental[station], model[station]
            fig, ax = plt.subplots(figsize=(6, 6))
            ax.plot(ex[:, ecol], ex[:, 1], "o", label="Experience")
            ax.plot(mod[:, mcol], mod[:, 1], "-", label="NASA CFL3D SSTm")
            ax.set(
                xlabel=label,
                ylabel="y/H",
                title=f"x/H={station}: {quantity} - NASA vs exp",
            )
            ax.grid(alpha=0.25)
            ax.legend()
            fig.tight_layout()
            name = f"11_profile_{quantity}_x{station}.png"
            _save_figure(fig, out, name)
            result.append(name)
    return result


def _single_zone(zones, filename):
    if len(zones) != 1:
        raise ValueError(
            f"{filename} must contain exactly one zone, found {sorted(zones)}"
        )
    return next(iter(zones.values()))


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--output-dir", default="plots_v76")
    parser.add_argument("--nasa-dir", default=None)
    parser.add_argument("--v75-log", default=None)
    parser.add_argument(
        "--cfdx-cf", default=None, help="CSV x_over_h,cf ; actual converged CFDX data"
    )
    parser.add_argument(
        "--cfdx-cp", default=None, help="CSV x_over_h,cp ; actual converged CFDX data"
    )
    parser.add_argument(
        "--openfoam-cf", default=None, help="CSV x_over_h,cf ; actual OpenFOAM data"
    )
    parser.add_argument(
        "--openfoam-cp", default=None, help="CSV x_over_h,cp ; actual OpenFOAM data"
    )
    args = parser.parse_args()
    out = _check_output_dir(args.output_dir)
    _check_output_target(out / "metrics_v76.json")
    inputs = [
        Path(value).resolve()
        for value in (
            args.v75_log,
            args.cfdx_cf,
            args.cfdx_cp,
            args.openfoam_cf,
            args.openfoam_cp,
        )
        if value
    ]
    if (out / "metrics_v76.json").resolve() in inputs:
        raise ValueError("metrics output must not overwrite an input file")
    cf_exp, cf_nasa, cp_exp, cp_nasa = CF_EXP, CF_NASA, CP_EXP_BOTTOM, CP_NASA
    raw_used = []
    if args.nasa_dir:
        root = Path(args.nasa_dir)
        if root.is_symlink() or not root.is_dir():
            raise ValueError(f"--nasa-dir is not a regular directory: {root}")
        for name, ncols, attr in [
            ("cf.exp.dat", 3, "cf_exp"),
            ("backstep_cfl3d_cf_sst.dat", 2, "cf_nasa"),
            ("cp.expnew.dat", 3, "cp_exp"),
            ("backstep_cfl3d_cp_sst.dat", 2, "cp_nasa"),
        ]:
            zones = load_tecplot(root / name, ncols)
            if not zones:
                continue
            raw_used.append(name)
            if attr == "cp_exp":
                bottom = [
                    values[:, :2]
                    for zone, values in zones.items()
                    if "bottom" in zone.lower()
                ]
                if len(bottom) != 1:
                    raise ValueError(
                        "cp.expnew.dat must contain exactly one bottom wall zone"
                    )
                cp_exp = bottom[0]
            elif attr == "cf_exp":
                cf_exp = _single_zone(zones, name)
            elif attr == "cf_nasa":
                cf_nasa = _single_zone(zones, name)
            elif attr == "cp_nasa":
                cp_nasa = _single_zone(zones, name)
    values = plot_bfs(out, cf_exp, cf_nasa, cp_exp, cp_nasa)
    generated = list(values.pop("generated_plots", []))
    values["experimental_nearwall_plots"] = plot_experimental_nearwall(out)
    generated += values["experimental_nearwall_plots"]
    code_curves = plot_code_curves(out, args)
    values.update(code_curves)
    generated += code_curves.get("user_supplied_comparison_plots", [])
    values["plot_source"] = (
        "NASA TMR raw Cf/Cp files supplied (all four parsed and validated)"
        if len(raw_used) == 4
        else "NASA TMR sparse numeric subset, with raw replacements where present"
    )
    values["raw_reference_files_used"] = raw_used
    if args.v75_log:
        values["v75_budget_plots"] = plot_budgets(out, parse_budgets(args.v75_log))
        generated += values["v75_budget_plots"]
    if args.nasa_dir:
        values["profile_plots"] = profile_plots(out, args.nasa_dir)
        generated += values["profile_plots"]
    # Only figures generated by this run are credited; stale PNG files from
    # an earlier run in the same directory are not this run's evidence.
    values["plots"] = sorted(set(generated))
    payload = _write_metrics(out, values)
    print(payload, end="")


if __name__ == "__main__":
    main()
