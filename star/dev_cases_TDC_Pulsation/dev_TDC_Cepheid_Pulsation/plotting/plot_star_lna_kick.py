#!/usr/bin/env python3

from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from mesa_reader import MesaData


PLOT_DIR = Path(__file__).resolve().parent
CASE_DIR = PLOT_DIR.parent
LOGS_DIR = CASE_DIR / "LOGS"
LNA_DIR = CASE_DIR / "LNA"


def read_integer_control(name):
    text = (CASE_DIR / "inlist_pulses").read_text()
    match = re.search(rf"^\s*{name}\s*=\s*([-+]?\d+)", text, re.MULTILINE)
    if match is None:
        raise ValueError(f"could not read {name} from inlist_pulses")
    return int(match.group(1))


def read_lna_table(filename):
    """Read the named columns and the metadata written with this run."""
    header = {}
    with (LNA_DIR / filename).open() as stream:
        for line in stream:
            fields = line.removeprefix("#").split()
            if fields[:1] == ["k"] or fields[:2] == ["mode", "control_mode_index"]:
                break
            if len(fields) == 2:
                header[fields[0]] = fields[1]
        else:
            raise ValueError(f"Missing LNA column names in {filename}")
        values = np.loadtxt(stream, ndmin=2)
    if values.shape[1] != len(fields):
        raise ValueError(f"Unexpected columns in {filename}")
    # Files written before peak normalization always used the surface.
    header.setdefault("star_LNA_kick_normalization", "surface")
    return np.rec.fromarrays(values.T, names=fields), header


def load_modes():
    table, header = read_lna_table("star_LNA_period_growth.data")
    if header["star_LNA_set_initial_velocity"] != "T":
        raise ValueError("No velocity kick was requested for this LNA calculation")

    # The saved controls need not match a later edit of inlist_pulses.
    components = []
    for i in (1, 2, 3):
        mode = int(header[f"star_LNA_kick_mode_{i}"])
        weight = float(header[f"star_LNA_kick_fraction_{i}"])
        if mode > 0 and weight > 0:
            components.append((mode, weight))
    selected = {mode for mode, _ in components}
    if not selected or selected != set(
        table.mode[table.selected_for_initial_velocity == 1]
    ):
        raise ValueError("Kick components disagree with the selected LNA modes")

    modes = {}
    variable = None
    for row in table:
        mode = int(row.mode)
        data, meta = read_lna_table(f"star_LNA_eigenfunction_{mode}.data")
        if variable is None:
            variable = meta["velocity_variable"]
            grid = data
        if (
            variable not in ("u", "v")
            or meta["velocity_variable"] != variable
            or int(meta["mode"]) != mode
            or int(meta["model_nz"]) != int(header["model_nz"])
            or any(
                meta[key] != header[key]
                for key in header
                if key.startswith("star_LNA_kick_")
            )
            or int(meta["eigen_index"]) != row.eigen_index
            or float(meta["sigma_real"]) != row.sigma_real
            or float(meta["sigma_imag"]) != row.sigma_imag
            or (meta["selected_for_initial_velocity"] == "T") != (mode in selected)
            or not np.array_equal(data.k, np.arange(1, int(header["nz"]) + 1))
            or not np.array_equal(data.q, grid.q)
            or not np.array_equal(data.r, grid.r)
        ):
            raise ValueError(f"Mismatched LNA eigenfunction for mode {mode}")
        modes[mode] = data
    return table, header, modes, components, variable


def velocity_kick(modes, components, header):
    """Match add_star_LNA_kick_component and set_star_LNA_velocity_from_eigenvector."""
    # re_v and im_v store the active variable, either face v or cell u.
    normalization = header.get("star_LNA_kick_normalization", "surface")
    if normalization not in ("surface", "peak"):
        raise ValueError(f"Unknown kick normalization {normalization}")
    combined = np.zeros(int(header["nz"]), dtype=complex)
    for mode, weight in components:
        data = modes[mode]
        velocity = data.re_v + 1j * data.im_v
        k = np.argmax(np.abs(velocity)) if normalization == "peak" else 0
        if abs(velocity[k]) <= 1e-99:
            raise ValueError(f"Zero {normalization} velocity in mode {mode}")
        combined += weight * (velocity / velocity[k])
    combined /= sum(weight for _, weight in components)
    # Peak sets the amplitude of the real kick after aligning the individual modes.
    scale = np.max(np.abs(combined.real)) if normalization == "peak" else combined[0]
    if not np.isfinite(combined).all() or abs(scale) <= 1e-99:
        raise ValueError("Invalid combined kick eigenfunction")

    combined /= scale
    # MESA zeros the velocity below an LNA envelope cut.
    kick = np.zeros(int(header["model_nz"]))
    kick[: len(combined)] = (
        float(header["star_LNA_kick_vsurf_km_per_sec"]) * combined.real
    )
    return kick, np.angle(combined)


def count_nodes(shape, threshold=0.0, mask=None):
    crossings = shape[:-1] * shape[1:] < 0.0
    crossings &= np.maximum(np.abs(shape[:-1]), np.abs(shape[1:])) > threshold
    if mask is not None:
        crossings &= mask[:-1]
    return int(np.count_nonzero(crossings))


def profile_for_model(model_number, pre_kick=False):
    """Never substitute a nearby model for an unsaved snapshot."""
    path = CASE_DIR / "profile_pre_kick.data"
    if pre_kick and path.is_file():
        profile = MesaData(str(path))
        if profile.model_number == model_number:
            return profile

    path = LOGS_DIR / "profiles.index"
    if path.is_file():
        index = np.loadtxt(path, dtype=int, skiprows=1, ndmin=2)
        if index.size:
            for number in index[index[:, 0] == model_number, 2][::-1]:
                path = LOGS_DIR / f"profile{number}.data"
                if path.is_file():
                    profile = MesaData(str(path))
                    if profile.model_number == model_number:
                        return profile
    return None


def kick_temperature(before, data, row, model_nz):
    # The RSG case usually has no profile at the kick. Its work table has
    # logT on precisely the grid used for the eigenfunction.
    n = len(data)
    if before is not None:
        if len(before.q) != model_nz or not np.allclose(
            before.q[:n], data.q, rtol=1e-10, atol=1e-14
        ):
            raise ValueError("Pre-kick profile and eigenfunction use different grids")
        return before.logT
    filename = f"star_LNA_work_{int(row.mode)}.data"
    if n == model_nz and (LNA_DIR / filename).is_file():
        work, meta = read_lna_table(filename)
        if (
            int(meta["mode"]) != row.mode
            or int(meta["eigen_index"]) != row.eigen_index
            or float(meta["sigma_real"]) != row.sigma_real
            or float(meta["sigma_imag"]) != row.sigma_imag
            or not np.array_equal(work.k, data.k)
            or not np.allclose(work.r_div_R, data.r / data.r[0], rtol=1e-10, atol=0)
        ):
            raise ValueError("LNA work file and eigenfunction do not match")
        return work.logT
    return None


def read_history():
    # Pulsation histories can be several GB. Read just the plotted columns.
    names = [
        "model_number",
        "day",
        "time_step_sec",
        "v_surf_km_s",
        "v_div_csound_surf",
        "num_retries",
    ]
    with (LOGS_DIR / "history.data").open() as stream:
        for _ in range(5):
            next(stream)
        fields = next(stream).split()
        values = np.loadtxt(
            stream, usecols=[fields.index(name) for name in names], ndmin=2
        )
    # Keep the last branch after a restart, as in MesaData.remove_backups.
    models = values[:, 0]
    keep = np.r_[models[:-1] < np.minimum.accumulate(models[:0:-1])[::-1], True]
    return np.rec.fromarrays(values[keep].T, names=names)


def plot_history(history, kick_model):
    kick_index = np.flatnonzero(history.model_number == kick_model)[0]
    kick_day = history.day[kick_index]
    time = history.day - kick_day
    use = time >= -50.0

    figure, axes = plt.subplots(3, 1, figsize=(9.0, 8.2), sharex=True)
    axes[0].semilogy(time[use], history.time_step_sec[use], color="#1f4e79")
    axes[0].set_ylabel("Timestep (s)")

    axes[1].plot(
        time[use], history.v_surf_km_s[use], color="#b33a3a", label=r"$v_{\rm surf}$"
    )
    axes[1].plot(
        time[use],
        history.v_div_csound_surf[use],
        color="#2e7d32",
        label=r"$v_{\rm surf}/c_s$",
    )
    axes[1].axhline(0.0, color="0.75", linewidth=0.8)
    axes[1].set_ylabel("Surface velocity")
    axes[1].legend(frameon=False, ncol=2)

    retry_increment = np.diff(history.num_retries, prepend=history.num_retries[0])
    axes[2].step(
        time[use],
        history.num_retries[use],
        where="post",
        color="#6a3d9a",
        label="cumulative retries",
    )
    axes[2].scatter(
        time[use][retry_increment[use] > 0],
        history.num_retries[use][retry_increment[use] > 0],
        s=14,
        color="#d17c00",
        label="accepted after retry",
        zorder=3,
    )
    axes[2].set_ylabel("Retries")
    axes[2].set_xlabel("Days from Star LNA kick")
    axes[2].legend(frameon=False)

    for axis in axes:
        axis.axvline(0.0, color="0.2", linestyle="--", linewidth=0.9)
        axis.grid(alpha=0.2)

    figure.suptitle("Nonlinear response to the Star LNA velocity kick")
    figure.tight_layout()
    figure.savefig(PLOT_DIR / "kick_history.png", dpi=180)
    plt.close(figure)


def plot_kick_profile(
    kick_model, kick, phase, variable, components, logT, profiles, history, normalization
):
    location = "cell" if variable == "u" else "face"
    coord = logT if logT is not None else np.arange(1, len(kick) + 1)
    xlabel = r"$\log_{10}(T/{\rm K})$" if logT is not None else "Zone from surface"
    limit = 4.2 if logT is not None else max(2, len(kick) // 10)
    if np.count_nonzero(coord <= limit) < 2:
        limit = coord[min(len(coord) - 1, max(1, len(coord) // 10))]

    figure, axes = plt.subplots(2, 2, figsize=(11.0, 7.8))
    full, outer = axes[0]
    for axis, title in zip((full, outer), ("Full model", "Near the surface")):
        zoom = axis is outer
        use = coord <= limit if zoom else slice(None)
        axis.plot(coord[use], kick[use], color="#b33a3a", lw=2, label="LNA kick")
        for number, profile, color in profiles:
            if profile is None or (zoom and number == kick_model):
                continue
            x = profile.logT if logT is not None else profile.zone
            use = x <= limit if zoom else slice(None)
            label = (
                f"Before (model {number})"
                if number == kick_model
                else f"Model {number}"
            )
            axis.plot(x[use], profile.vel_km_per_s[use], "--", color=color, label=label)
        if not zoom:
            axis.axhline(0.0, color="0.75", linewidth=0.8, zorder=0)
        axis.set(xlabel=xlabel, ylabel="Velocity (km/s)", title=title)
        if len(axis.get_legend_handles_labels()[0]) > 1:
            axis.legend(frameon=False)

    axes[1, 0].plot(coord[: len(phase)], phase / np.pi, color="#6a3d9a")
    axes[1, 0].axhline(0, color="0.75", linewidth=0.8, zorder=0)
    axes[1, 0].set(
        xlabel=xlabel,
        ylabel=r"Phase ($\pi$ rad)",
        title="Velocity phase relative to the surface"
        if normalization == "surface"
        else "Velocity phase after aligning each mode at its peak",
    )

    # The target history row precedes assignment. The next row is already evolved.
    offset = history.model_number - kick_model
    use = (offset > 0) & (offset <= 200)
    response = axes[1, 1]
    if use.any():
        response.plot(
            offset[use],
            history.v_surf_km_s[use],
            ".-",
            ms=2,
            color="#1f4e79",
            label="Accepted steps",
        )
    response.scatter(
        [0], history.v_surf_km_s[offset == 0], color="0.45", label="Before"
    )
    response.scatter([0], [kick[0]], color="#b33a3a", label="LNA kick", zorder=3)
    response.set(
        xlabel="Steps after kick",
        ylabel="Velocity (km/s)",
        title=f"Outermost {location}",
    )
    response.legend(frameon=False)
    for axis in axes.flat:
        axis.grid(alpha=0.2)
    modes = " + ".join(str(mode) for mode, _ in components)
    figure.suptitle(
        f"Reconstructed Star LNA kick at model {kick_model}   ·   {location} velocity ${variable}$   ·   mode {modes}"
    )
    figure.tight_layout()
    figure.savefig(PLOT_DIR / "kick_profile.png", dpi=180)
    plt.close(figure)


def collect_mode_quality(table, modes, variable, logT):
    records = []
    for row in table:
        mode = int(row.mode)
        data = modes[mode]
        dlnr = data.re_lnR + 1j * data.im_lnR
        displacement = data.r * dlnr
        outer = logT[: len(data)] < 5.0 if logT is not None else None
        if abs(displacement[0]) > 0:
            real_slice = (displacement / displacement[0]).real
            nodes = count_nodes(real_slice)
            nodes_001 = count_nodes(real_slice, threshold=1e-2)
            outer_nodes = (
                count_nodes(real_slice, 1e-3, outer) if outer is not None else None
            )
        else:
            nodes = nodes_001 = outer_nodes = None

        # The radius equation involves the face velocity. For u the saved
        # velocity is at the cell center, so use the solver residual instead.
        record = dict(
            mode=mode,
            period=row.period_days,
            growth=row.logKE_per_cycle,
            selected=bool(row.selected_for_initial_velocity),
            nodes=nodes,
            nodes_001=nodes_001,
            outer_nodes=outer_nodes,
            residual=row.max_eigenvector_residual,
        )
        if variable == "v":
            velocity_term = (data.re_v + 1j * data.im_v) / data.r
            radius_term = complex(row.sigma_real, row.sigma_imag) * dlnr
            scale = np.abs(velocity_term) + np.abs(radius_term) + np.finfo(float).tiny
            balance = np.abs(velocity_term - radius_term) / scale
            ratio = np.abs(velocity_term) / np.maximum(
                np.abs(radius_term), np.finfo(float).tiny
            )
            record.update(
                median_balance=np.median(balance),
                max_balance=np.max(balance),
                median_ratio=np.median(ratio),
            )
        records.append(record)
    return records


def plot_mode_quality(records, variable):
    mode = np.array([record["mode"] for record in records])
    nodes = np.array([record["nodes_001"] for record in records], dtype=float)
    growth = np.array([record["growth"] for record in records])
    selected = np.array([record["selected"] for record in records])

    figure, axes = plt.subplots(3, 1, figsize=(9.0, 8.4), sharex=True)
    axes[0].bar(mode, nodes, color=np.where(selected, "#b33a3a", "#1f4e79"))
    axes[0].set_ylabel("Displacement nodes\nabove 1%\nof surface amplitude")

    if variable == "v":
        ratio = [record["median_ratio"] for record in records]
        axes[1].semilogy(mode, ratio, "o-", color="#6a3d9a")
        axes[1].axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
        axes[1].set_ylabel(r"Median $|\delta v/r|/|\sigma\delta\ln R|$")
    else:
        residuals = [record["residual"] for record in records]
        axes[1].semilogy(mode, residuals, "o-", color="#6a3d9a")
        axes[1].set_ylabel("Max. eigenvector residual")

    axes[2].plot(mode, growth, "o-", color="#2e7d32")
    axes[2].axhline(0.0, color="0.65", linewidth=0.8)
    axes[2].scatter(
        mode[selected],
        growth[selected],
        s=55,
        facecolors="none",
        edgecolors="#b33a3a",
        linewidths=1.5,
        label="kick mode",
    )
    axes[2].set_ylabel("log KE per cycle")
    axes[2].set_xlabel("One-based selected mode")
    axes[2].legend(frameon=False)

    for axis in axes:
        axis.set_xticks(mode)
        axis.grid(alpha=0.2)

    figure.suptitle("Selected-mode quality checks")
    figure.tight_layout()
    figure.savefig(PLOT_DIR / "mode_quality.png", dpi=180)
    plt.close(figure)


def write_diagnostics(
    history, kick_model, kick, variable, components, logT, profiles, records, normalization
):
    i = np.flatnonzero(history.model_number == kick_model)[0]
    peak = np.argmax(np.abs(kick))
    lines = [
        "Star LNA kick diagnostics",
        "=========================",
        "",
        f"kick model: {kick_model}",
        f"kick normalization: {normalization}",
        f"velocity variable: {variable} ({'cell' if variable == 'u' else 'face'})",
        "one-based modes and relative weights: "
        + ", ".join(f"{mode} ({weight:g})" for mode, weight in components),
        f"reconstructed surface velocity: {kick[0]:.8g} km/s",
        f"maximum absolute velocity: {abs(kick[peak]):.8g} km/s at k = {peak + 1}",
        f"velocity sign changes: {count_nodes(kick)}",
    ]
    crossings = np.flatnonzero(kick[:-1] * kick[1:] < 0.0)
    if crossings.size:
        k = crossings[0]
        lines.append(f"first velocity sign change: zones {k + 1} to {k + 2}")
        lines.append(
            f"first sign-change velocities: {kick[k]:.8g} to {kick[k + 1]:.8g} km/s"
        )
        if logT is not None:
            lines.append(
                f"first sign-change logT interval: {logT[k]:.8g} to {logT[k + 1]:.8g}"
            )

    for number, profile, _ in profiles:
        if profile is None:
            lines.append(f"no saved profile for model {number}")
    lines.append(f"accepted timestep before kick: {history.time_step_sec[i]:.8g} s")
    if i + 1 < len(history) and history.model_number[i + 1] == kick_model + 1:
        lines.extend(
            [
                f"first evolved surface velocity: {history.v_surf_km_s[i + 1]:.8g} km/s",
                f"first evolved surface Mach number: {history.v_div_csound_surf[i + 1]:.8g}",
                f"first accepted timestep after kick: {history.time_step_sec[i + 1]:.8g} s",
                f"timestep reduction factor: {history.time_step_sec[i] / history.time_step_sec[i + 1]:.8g}",
                f"retries before first accepted post-kick step: {int(history.num_retries[i + 1] - history.num_retries[i])}",
            ]
        )
    lines.append(
        f"elapsed simulated time after kick: {history.day[-1] - history.day[i]:.8g} days"
    )

    lines.extend(
        [
            "",
            "Selected mode table",
            "-------------------",
            "Node counts refer to the real, surface-normalized radial displacement.",
            "Outer nodes use logT < 5 and amplitude above 0.1%.",
        ]
    )
    columns = "mode period_days logKE nodes nodes_gt_0.01 outer_nodes max_eigenvector_residual"
    if variable == "v":
        columns += " median_balance max_balance median_amplitude_ratio"
    lines.append(columns)
    for record in records:
        counts = " ".join(
            str(record[key]) if record[key] is not None else "NA"
            for key in ("nodes", "nodes_001", "outer_nodes")
        )
        line = (
            f"{record['mode']:4d} {record['period']:12.5e} {record['growth']:12.5e} "
            f"{counts} {record['residual']:12.5e}"
        )
        if variable == "v":
            line += (
                f" {record['median_balance']:12.5e} {record['max_balance']:12.5e}"
                f" {record['median_ratio']:12.5e}"
            )
        lines.append(line)
    (PLOT_DIR / "kick_diagnostics.txt").write_text("\n".join(lines) + "\n")


def main():
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
        }
    )

    kick_model = read_integer_control("star_LNA_model_number")
    table, header, modes, components, variable = load_modes()
    kick, phase = velocity_kick(modes, components, header)
    normalization = header["star_LNA_kick_normalization"]
    history = read_history()
    if kick_model not in history.model_number:
        raise ValueError(f"Kick model {kick_model} is absent from history.data")

    profiles = [
        (
            kick_model + offset,
            profile_for_model(kick_model + offset, offset == 0),
            color,
        )
        for offset, color in ((0, "0.45"), (10, "#d17c00"), (200, "#2e7d32"))
    ]
    first_mode = components[0][0]
    row = table[table.mode == first_mode][0]
    logT = kick_temperature(profiles[0][1], modes[first_mode], row, len(kick))
    records = collect_mode_quality(table, modes, variable, logT)

    plot_history(history, kick_model)
    plot_kick_profile(
        kick_model, kick, phase, variable, components, logT, profiles, history, normalization
    )
    plot_mode_quality(records, variable)
    write_diagnostics(
        history, kick_model, kick, variable, components, logT, profiles, records, normalization
    )


if __name__ == "__main__":
    main()
