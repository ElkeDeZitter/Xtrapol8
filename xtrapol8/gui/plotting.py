"""Matplotlib plot generation for the Xtrapol8 Qt results viewer."""

import math
import os
import pickle

import matplotlib.colors as mcolors
import numpy as np
from matplotlib import cm
from matplotlib.figure import Figure

from ..Fextr_utils import get_name


class Xtrapol8Plotter:
    """Generate the Main-tab and occupancy-tab plots."""

    """Matplotlib plot generation for the Xtrapol8 Qt results viewer."""

import math
import os
import pickle

import matplotlib.colors as mcolors
import numpy as np
from matplotlib import cm
from matplotlib.figure import Figure

from ..Fextr_utils import get_name


class Xtrapol8Plotter:
    """Generate the Main-tab and occupancy-tab plots."""

    def _add_right_legend(self, axes=None, fontsize="small"):
        """Combine plot legends and place one legend to the right."""

        if axes is None:
            axes = self.figure.axes
        elif hasattr(axes, "flat"):
            axes = list(axes.flat)
        elif not isinstance(axes, (list, tuple)):
            axes = [axes]

        handles = []
        labels = []
        seen = set()

        for ax in axes:
            if ax is None:
                continue

            ax_handles, ax_labels = ax.get_legend_handles_labels()

            for handle, label in zip(ax_handles, ax_labels):
                if label and not label.startswith("_") and label not in seen:
                    handles.append(handle)
                    labels.append(label)
                    seen.add(label)

        if handles:
            self.figure.legend(
                handles,
                labels,
                loc="center left",
                bbox_to_anchor=(0.82, 0.5),
                fontsize=fontsize,
                framealpha=0.5,
            )

        self.figure.subplots_adjust(right=0.75, top=0.86, bottom=0.16)

    # Main tab plots

    def plot_k_estimation(self, pickle_file):
        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, k_av_lst, k_max_lst, k_min_lst = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("k-weight")
        ax1.plot(bin_res_cent_lst, k_av_lst, marker=".", label="Average k", color="red")
        ax1.tick_params(axis="y")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, 1)

        ax2 = ax1.twinx()
        ax2.fill_between(
            bin_res_cent_lst, k_max_lst, k_min_lst,
            color="red", alpha=0.2, label="k range"
        )
        ax2.set_ylim(0, 1)
        ax2.tick_params(axis="y")
        ax2.set_ylabel("k-weight")

        self._add_right_legend([ax1, ax2])

        ax1.set_title(
            "Average k for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_Riso_CCiso(self, pickle_file):
        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, r_work_lst, cc_work_lst, r_work, cc_work = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("Riso", color="red")
        ax1.plot(
            bin_res_cent_lst, r_work_lst, marker=".", color="red",
            linewidth=2, label="Riso; overall %.4f" % r_work
        )

        ax2 = ax1.twinx()
        ax2.plot(
            bin_res_cent_lst, cc_work_lst, marker="^", markersize=5,
            color="green", linewidth=2, label="CCiso; overall %.4f" % cc_work
        )
        ax2.set_ylabel("CCiso", color="green")

        self._add_right_legend([ax1, ax2], right=0.70)

        ax1.set_title(
            "Riso and CCiso for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_q_estimation(self, pickle_file="q_estimation.pickle"):
        """Plot q-weight estimation."""

        if not os.path.isfile(pickle_file):
            return None

        try:
            with open(pickle_file, "rb") as stats_file:
                bin_res_cent_lst, q_av_lst, q_max_lst, q_min_lst = pickle.load(stats_file)
        except Exception:
            with open(pickle_file, "rb") as stats_file:
                bin_res_cent_lst, q_max_lst, q_min_lst = pickle.load(stats_file)
            q_av_lst = None

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("q-weight")

        if q_av_lst is not None:
            ax1.plot(bin_res_cent_lst, q_av_lst, marker=".", label="Average q", color="red")

        ax1.tick_params(axis="y")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, 1)

        ax2 = ax1.twinx()
        ax2.fill_between(
            bin_res_cent_lst, q_max_lst, q_min_lst,
            color="red", alpha=0.2, label="q range"
        )
        ax2.set_ylim(0, 1)
        ax2.tick_params(axis="y")
        ax2.set_ylabel("q-weight")

        self._add_right_legend([ax1, ax2])

        ax1.set_title(
            "Average q for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_Neg_Pos_reflections(self, map_type, pickle_file):
        """Plot negative and positive ESFA counts for one map type."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        records = [record for record in records if record[1] == map_type]
        if not records:
            return None

        self.figure = Figure(figsize=(10, 5))
        ax0, ax2 = self.figure.subplots(1, 2)
        ax1, ax3 = ax0.twinx(), ax2.twinx()

        for record in records:
            occ = float(record[0])
            neg_count = float(record[-1])
            pos_count = float(record[3])

            ax0.plot(occ, neg_count, marker="o", color="red", label=map_type)
            ax2.plot(occ, pos_count, marker="o", color="red", label=map_type)

        ax0.set_ylim(0, float(records[-1][2]))
        ax1.set_ylim(0, 100)
        ax2.set_ylim(0, float(records[-1][2]))
        ax3.set_ylim(0, 100)

        ax0.set_xlabel("Triggered state occupancy")
        ax0.set_ylabel("Absolute number")
        ax1.set_ylabel("Percentage of total number of ESFAs")
        ax0.set_title(
            "%s: Negative ESFAs" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )

        ax2.set_xlabel("Triggered state occupancy")
        ax2.set_ylabel("Absolute number")
        ax3.set_ylabel("Percentage of total number of ESFAs")
        ax2.set_title(
            "%s: Positive ESFAs" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )

        self.figure.subplots_adjust(
            hspace=0.25, wspace=0.8, left=0.09, right=0.75, top=0.86, bottom=0.16
        )
        return self.figure

    def plot_refinement_Rfactors_per_alpha(self, map_type, pickle_file):
        """Plot R-factors from reciprocal-space refinement."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            occ_lst, r_work_lst, r_free_lst, r_diff_lst = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        ax0.plot(occ_lst, r_work_lst, color="red", marker="o", label="Rwork")
        ax0.plot(
            occ_lst, r_free_lst, color="blue", marker="s",
            markersize=5, label="Rfree"
        )
        ax1.plot(
            occ_lst, r_diff_lst, color="green",
            marker="^", label="Rfree-Rwork"
        )

        ax0.set_xlabel("Triggered state occupancy")
        ax0.set_ylabel("R-factor")
        ax1.set_ylabel("R-factor difference", color="green")

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "R-factors after reciprocal space refinement with %s" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_alpha_occupancy_determination(self, map_type, pickle_file):
        """Plot alpha and occupancy determination."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                alphas, occupancies, pos, neg, pos_neg_sum, reference,
                pearsonCC, alpha, occ, alpha_CC, occ_CC, alphafound
            ) = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 10))
        axes = self.figure.subplots(2, 2)

        pos_features = (
            np.zeros(len(pos)) if reference[0] == 0
            else np.asarray(pos) / reference[0]
        )
        neg_features = (
            np.zeros(len(neg)) if reference[1] == 0
            else np.asarray(neg) / reference[1]
        )
        all_features = (
            np.zeros(len(pos_neg_sum)) if reference[2] == 0
            else np.asarray(pos_neg_sum) / reference[2]
        )

        axes[0, 0].plot(
            alphas, pos_features, "o", color="green", label="Positive features"
        )
        axes[0, 0].plot(
            alphas, neg_features, "s", markersize=5,
            color="red", label="Negative features"
        )
        axes[0, 0].plot(
            alphas, all_features, "^", color="k", label="All features"
        )
        axes[0, 0].set_xlim(np.min(alphas) * 0.95, np.max(alphas) * 1.05)
        axes[0, 0].set_xlabel("Alpha value = 1/occupancy")
        axes[0, 0].set_ylabel("Normalized\ndifference map signal")

        axes[0, 1].plot(
            occupancies, pos_features, "o", color="green", label="Positive features"
        )
        axes[0, 1].plot(
            occupancies, neg_features, "s", markersize=5,
            color="red", label="Negative features"
        )
        axes[0, 1].plot(
            occupancies, all_features, "^", color="k", label="All features"
        )
        axes[0, 1].set_xlim(
            np.min(occupancies) * 0.95, np.max(occupancies) * 1.05
        )
        axes[0, 1].set_xlabel("Triggered state occupancy")
        axes[0, 1].set_ylabel("Normalized\ndifference map signal")

        axes[1, 0].plot(
            alphas, pearsonCC, "X", color="blue", label="Pearson CC"
        )
        axes[1, 0].set_xlim(np.min(alphas) * 0.95, np.max(alphas) * 1.05)
        axes[1, 0].set_ylabel("Pearson CC")
        axes[1, 0].set_xlabel("Alpha value = 1/occupancy")

        axes[1, 1].plot(
            occupancies, pearsonCC, "X", color="blue", label="Pearson CC"
        )
        axes[1, 1].set_xlim(
            np.min(occupancies) * 0.95, np.max(occupancies) * 1.05
        )
        axes[1, 1].set_xlabel("Triggered state occupancy")
        axes[1, 1].set_ylabel("Pearson CC")

        if alphafound:
            axes[0, 0].set_title(
                "Alpha determination", fontsize="medium", fontweight="bold"
            )
            axes[0, 1].set_title(
                "Occupancy determination", fontsize="medium", fontweight="bold"
            )
            ymax = 1 if reference[2] == 0 else np.max(pos_neg_sum / reference[2])

            axes[0, 0].vlines(
                alpha, ymin=0, ymax=ymax, color="magenta", linestyles="dashed"
            )
            axes[0, 1].vlines(
                occ, ymin=0, ymax=ymax, color="magenta", linestyles="dashed"
            )
            axes[1, 0].vlines(
                alpha_CC, ymin=0, ymax=np.max(pearsonCC),
                color="magenta", linestyles="dashed"
            )
            axes[1, 1].vlines(
                occ_CC, ymin=0, ymax=np.max(pearsonCC),
                color="magenta", linestyles="dashed"
            )
        else:
            axes[0, 0].set_title(
                "Alpha determination IMPOSSIBLE",
                fontsize="medium",
                fontweight="bold",
            )
            axes[0, 0].text(
                np.min(alphas), 0.5,
                "no peaks found in at least one of the maps\n for the selected residues"
            )
            axes[0, 1].set_title(
                "Occupancy determination IMPOSSIBLE",
                fontsize="medium",
                fontweight="bold",
            )
            axes[0, 1].text(
                np.min(occupancies), 0.5,
                "no peaks found in at least one of the maps\n for the selected residues"
            )

        self._add_right_legend(axes.flatten(), fontsize="small")
        self.figure.subplots_adjust(
            hspace=0.25, wspace=0.8, left=0.09, top=0.86, bottom=0.16
        )
        return self.figure

    def plot_Fextrsigmas(self, map_type, pickle_file="Fextr_binstats.pickle"):
        """Plot extrapolated structure-factor values and sigmas."""

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        records = [record for record in records if record[2] == map_type]
        if not records:
            return None

        mn, mx = 0, 0
        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        for record in records:
            occ, _, _, bin_res_cent_lst, fextr_data_lst, fextr_sigmas_lst, _, _ = record
            color_data = cm.Reds(int(np.log(1 / occ) * 100))
            color_sigma = cm.Blues(int(np.log(1 / occ) * 100))

            ax0.plot(
                bin_res_cent_lst, fextr_data_lst, marker=".",
                color=color_data, label="%s, occ = %.3f" % (map_type, occ)
            )
            ax1.plot(
                bin_res_cent_lst, fextr_sigmas_lst, marker="x",
                linestyle="--", color=color_sigma,
                label="sig(%s), occ = %.3f" % (map_type, occ)
            )

            mn = min(mn, min(fextr_data_lst[1:]), min(fextr_sigmas_lst[1:]))
            mx = max(mx, max(fextr_data_lst[1:]), max(fextr_sigmas_lst[1:]))

        ax0.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax0.set_xlabel("Resolution (A)")
        ax0.set_ylabel("ESFAs", color="tab:red")
        ax0.set_ylim(mn, mx)
        ax1.set_ylim(mn, mx)
        ax1.set_ylabel("sig(ESFAs)", color="tab:blue")

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "%s for high resolution reflections" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_FoFosigmas(self, pickle_file="Fextr_binstats.pickle"):
        """Plot FoFo values and sigmas."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                _, FoFo_type, _, bin_res_cent_lst, _, _,
                fdif_data_lst, fdif_sigmas_lst
            ) = pickle.load(stats_file)

        mn = min(0, min(fdif_data_lst[1:]), min(fdif_sigmas_lst[1:]))
        mx = max(0, max(fdif_data_lst[1:]), max(fdif_sigmas_lst[1:]))

        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        ax0.plot(
            bin_res_cent_lst, fdif_data_lst, marker=".",
            color="tab:red", label=FoFo_type
        )
        ax1.plot(
            bin_res_cent_lst, fdif_sigmas_lst, marker="x",
            linestyle="--", color="tab:blue", label="sig(%s)" % FoFo_type
        )

        ax0.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax0.set_xlabel("Resolution (A)")
        ax0.set_ylabel(FoFo_type, color="tab:red")
        ax1.set_ylabel("sig(%s)" % FoFo_type, color="tab:blue")
        ax0.set_ylim(mn, mx)
        ax1.set_ylim(mn, mx)

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "%s for high resolution reflections" % FoFo_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    # Occupancy tab plots

    def plot_FsigF(self, pickle_file):
        """Plot <F/sig(F)> for the selected occupancy and map type."""

        prefix = get_name(pickle_file)
        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, f_sigf_lst, s, l, ids, idl = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)

        f_sigf_lst = np.asarray(f_sigf_lst)
        bin_res_cent_lst = np.asarray(bin_res_cent_lst)
        s = np.full((len(f_sigf_lst), 1), 0.8)
        l = np.full((len(f_sigf_lst), 1), 1.2)

        ax1.plot(
            bin_res_cent_lst, f_sigf_lst,
            marker=".", label="<F/sig(F)>", color="red"
        )
        ax1.plot(
            bin_res_cent_lst, s, linestyle=":",
            label="<F/sig(F)> = 0.8", color="blue"
        )
        ax1.plot(
            bin_res_cent_lst, l, linestyle=":",
            label="<F/sig(F)> = 1.2", color="green"
        )
        ax1.plot(
            [ids], [0.8], marker="s", markersize=3,
            color="blue", label="estimation: %.2f A" % ids
        )
        ax1.plot(
            [idl], [1.2], marker="^", markersize=5,
            color="green", label="estimation: %.2f A" % idl
        )

        ax1.set_xlabel("Resolution (A)")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylabel("<F/sig(F)>")

        self._add_right_legend(ax1, fontsize="small")

        ax1.set_title(
            "%s: <F/sig(F)> for high resolution reflections" % prefix,
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_negativereflections(self, pickle_file):
        """Plot negative ESFAs and completeness for one occupancy."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                bin_res_cent_lst, neg_lst, neg_percent_lst,
                comp_lst, comp_true_lst, s
            ) = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1, ax3 = self.figure.subplots(1, 2)

        ax1.plot(
            bin_res_cent_lst, neg_lst,
        )
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, np.max(neg_lst))
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("Absolute number of negative ESFAs", color="red")
        ax1.set_title(
            "Negative ESFAs for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )

        ax2 = ax1.twinx()
        ax2.plot(
            bin_res_cent_lst, neg_percent_lst,
            marker="s", markersize=3, label="% Neg. ESFAs", color="blue"
        )
        ax2.set_ylim(0, 100)
        ax2.set_ylabel("Percentage of negative ESFAs (%)", color="blue")

        s = np.full(len(bin_res_cent_lst), 90)
        ax3.plot(
            bin_res_cent_lst, comp_lst,
            marker=".", label="Completeness", color="red"
        )
        ax3.plot(
            bin_res_cent_lst, comp_true_lst,
            marker="s", markersize=3, label="True completeness", color="blue"
        )
        ax3.plot(
            bin_res_cent_lst, s,
            linestyle=":", label="90 (%) Completeness", color="green"
        )
        ax3.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax3.set_ylim(0, 100)
        ax3.set_xlabel("Resolution (A)")
        ax3.set_ylabel("Completeness (%)")
        ax3.set_title(
            "Completeness for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
            
        )

        self._add_right_legend([ax1, ax2, ax3], fontsize="small")
        self.figure.subplots_adjust(
            left=0.09, top=0.86, bottom=0.16, wspace=0.8
        )
        return self.figure

    @staticmethod
    def make_colormap(seq):
        """Create the custom blue-white-red DDM colormap."""

        seq = [(None,) * 3, 0.0] + list(seq) + [1.0, (None,) * 3]
        cdict = {"red": [], "green": [], "blue": []}

        for i, item in enumerate(seq):
            if isinstance(item, float):
                r1, g1, b1 = seq[i - 1]
                r2, g2, b2 = seq[i + 1]
                cdict["red"].append([item, r1, r2])
                cdict["green"].append([item, g1, g2])
                cdict["blue"].append([item, b1, b2])

        return mcolors.LinearSegmentedColormap("CustomMap", cdict)

    def plot_ddm(self, pickle_file, scale=None):
        """Plot the distance-difference matrix for each chain."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        if not records:
            return None

        chains = list(dict.fromkeys(record[0] for record in records))
        num_chains = len(chains)
        n_cols = 1 if num_chains == 1 else 2
        n_rows = int(math.ceil(num_chains / n_cols))

        if scale is None:
            scale = max(
                max(np.max(record[1]), abs(np.min(record[1])))
                for record in records
            )

        if n_rows == n_cols == 1:
            self.figure = Figure(figsize=(10, 10), tight_layout=True)
        else:
            self.figure = Figure(
                figsize=(10 * n_rows, 5 * n_cols),
                tight_layout=True,
            )

        axs = self.figure.subplots(n_rows, n_cols, squeeze=False)
        c = mcolors.ColorConverter().to_rgb
        rvb = self.make_colormap([
            c("blue"), c("white"), 0.40, c("white"),
            0.60, c("white"), c("red")
        ])

        col, row, old_chain_id = -1, -1, None

        for ID, ddm_residue, seq_info_unique in records:
            if ID != old_chain_id:
                if col == 0:
                    col = 1
                else:
                    col = 0
                    row += 1

            mask = np.zeros_like(ddm_residue, dtype=bool)
            mask[np.triu_indices_from(mask)] = True
            FINAL2 = np.ma.array(ddm_residue, mask=mask)

            tick_jump = max(1, int(np.round(len(seq_info_unique) / 15, 0)))
            seq_ticks = seq_info_unique[0::tick_jump]
            tick_pos = [x * tick_jump for x in range(len(seq_ticks))]

            img = axs[row, col].imshow(
                FINAL2, cmap=rvb, vmin=-scale, vmax=scale
            )
            axs[row, col].set_xticks(tick_pos)
            axs[row, col].set_xticklabels(seq_ticks)

            for tick in axs[row, col].get_xticklabels():
                tick.set_rotation(90)

            axs[row, col].set_yticks(tick_pos)
            axs[row, col].set_yticklabels(seq_ticks)
            axs[row, col].set_title(
                "Chain %s" % ID, fontsize="medium", fontweight="bold"
            )
            axs[row, col].set_xlabel("Residues")
            axs[row, col].set_ylabel("Residues")
            axs[row, col].spines["top"].set_visible(False)
            axs[row, col].spines["right"].set_visible(False)
            self.figure.colorbar(
                img, ax=axs[row, col], fraction=0.046, pad=0.04
            )

            old_chain_id = ID

        return self.figure

    # Plot dispatch

    def create_main_plot(self, pickle_file, map_type=None):
        """Select the appropriate Main-tab plot from its filename."""

        filename = os.path.basename(pickle_file)

        if filename == "Riso_CCiso.pickle":
            return self.plot_Riso_CCiso(pickle_file)
        if filename == "q_estimation.pickle":
            return self.plot_q_estimation(pickle_file)
        if filename == "k_estimation.pickle":
            return self.plot_k_estimation(pickle_file)
        if filename == "Fextr_negative.pickle":
            if map_type is None:
                raise ValueError("map_type is required for Fextr_negative.pickle")
            return self.plot_Neg_Pos_reflections(map_type, pickle_file)
        if filename == "Fextr_binstats.pickle":
            if map_type is None:
                return self.plot_FoFosigmas(pickle_file)
            return self.plot_Fextrsigmas(map_type, pickle_file)
        if filename.startswith("alpha_occupancy_determination_"):
            if map_type is None:
                map_type = filename[
                    len("alpha_occupancy_determination_"):-len(".pickle")
                ]
            return self.plot_alpha_occupancy_determination(map_type, pickle_file)

        suffix = "_refinement_R-factors_per_alpha.pickle"
        if filename.endswith(suffix):
            if map_type is None:
                map_type = filename[:-len(suffix)]
            return self.plot_refinement_Rfactors_per_alpha(map_type, pickle_file)

        raise ValueError("Unsupported Main-tab plot file: %s" % filename)

    def create_occupancy_plot(self, pickle_file):
        """Select the occupancy-tab plot using the legacy filename rules."""

        filename = os.path.basename(pickle_file)
        if "negative_reflections" in filename:
            return self.plot_negativereflections(pickle_file)
        if filename.startswith("ddm_"):
            return self.plot_ddm(pickle_file)
        return self.plot_FsigF(pickle_file)


    # Main tab plots

    def plot_k_estimation(self, pickle_file):
        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, k_av_lst, k_max_lst, k_min_lst = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("k-weight")
        ax1.plot(bin_res_cent_lst, k_av_lst, marker=".", label="Average k", color="red")
        ax1.tick_params(axis="y")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, 1)

        ax2 = ax1.twinx()
        ax2.fill_between(
            bin_res_cent_lst, k_max_lst, k_min_lst,
            color="red", alpha=0.2, label="k range"
        )
        ax2.set_ylim(0, 1)
        ax2.tick_params(axis="y")
        ax2.set_ylabel("k-weight")

        self._add_right_legend([ax1, ax2])

        ax1.set_title(
            "Average k for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_Riso_CCiso(self, pickle_file):
        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, r_work_lst, cc_work_lst, r_work, cc_work = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("Riso", color="red")
        ax1.plot(
            bin_res_cent_lst, r_work_lst, marker=".", color="red",
            linewidth=2, label="Riso; overall %.4f" % r_work
        )

        ax2 = ax1.twinx()
        ax2.plot(
            bin_res_cent_lst, cc_work_lst, marker="^", markersize=5,
            color="green", linewidth=2, label="CCiso; overall %.4f" % cc_work
        )
        ax2.set_ylabel("CCiso", color="green")

        self._add_right_legend([ax1, ax2])

        ax1.set_title(
            "Riso and CCiso for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_q_estimation(self, pickle_file="q_estimation.pickle"):
        """Plot q-weight estimation."""

        if not os.path.isfile(pickle_file):
            return None

        try:
            with open(pickle_file, "rb") as stats_file:
                bin_res_cent_lst, q_av_lst, q_max_lst, q_min_lst = pickle.load(stats_file)
        except Exception:
            with open(pickle_file, "rb") as stats_file:
                bin_res_cent_lst, q_max_lst, q_min_lst = pickle.load(stats_file)
            q_av_lst = None

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("q-weight")

        if q_av_lst is not None:
            ax1.plot(bin_res_cent_lst, q_av_lst, marker=".", label="Average q", color="red")

        ax1.tick_params(axis="y")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, 1)

        ax2 = ax1.twinx()
        ax2.fill_between(
            bin_res_cent_lst, q_max_lst, q_min_lst,
            color="red", alpha=0.2, label="q range"
        )
        ax2.set_ylim(0, 1)
        ax2.tick_params(axis="y")
        ax2.set_ylabel("q-weight")

        self._add_right_legend([ax1, ax2])

        ax1.set_title(
            "Average q for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_Neg_Pos_reflections(self, map_type, pickle_file):
        """Plot negative and positive ESFA counts for one map type."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        records = [record for record in records if record[1] == map_type]
        if not records:
            return None

        self.figure = Figure(figsize=(10, 5))
        ax0, ax2 = self.figure.subplots(1, 2)
        ax1, ax3 = ax0.twinx(), ax2.twinx()

        for record in records:
            occ = float(record[0])
            neg_count = float(record[-1])
            pos_count = float(record[3])

            ax0.plot(occ, neg_count, marker="o", color="red", label=map_type)
            ax2.plot(occ, pos_count, marker="o", color="red", label=map_type)

        ax0.set_ylim(0, float(records[-1][2]))
        ax1.set_ylim(0, 100)
        ax2.set_ylim(0, float(records[-1][2]))
        ax3.set_ylim(0, 100)

        ax0.set_xlabel("Triggered state occupancy")
        ax0.set_ylabel("Absolute number")
        ax1.set_ylabel("Percentage of total number of ESFAs")
        ax0.set_title(
            "%s: Negative ESFAs" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )

        ax2.set_xlabel("Triggered state occupancy")
        ax2.set_ylabel("Absolute number")
        ax3.set_ylabel("Percentage of total number of ESFAs")
        ax2.set_title(
            "%s: Positive ESFAs" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )

        self.figure.subplots_adjust(
            hspace=0.25, wspace=0.8, left=0.09, right=0.75, top=0.86, bottom=0.16
        )
        return self.figure

    def plot_refinement_Rfactors_per_alpha(self, map_type, pickle_file):
        """Plot R-factors from reciprocal-space refinement."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            occ_lst, r_work_lst, r_free_lst, r_diff_lst = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        ax0.plot(occ_lst, r_work_lst, color="red", marker="o", label="Rwork")
        ax0.plot(
            occ_lst, r_free_lst, color="blue", marker="s",
            markersize=5, label="Rfree"
        )
        ax1.plot(
            occ_lst, r_diff_lst, color="green",
            marker="^", label="Rfree-Rwork"
        )

        ax0.set_xlabel("Triggered state occupancy")
        ax0.set_ylabel("R-factor")
        ax1.set_ylabel("R-factor difference", color="green")

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "R-factors after reciprocal space refinement with %s" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_alpha_occupancy_determination(self, map_type, pickle_file):
        """Plot alpha and occupancy determination."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                alphas, occupancies, pos, neg, pos_neg_sum, reference,
                pearsonCC, alpha, occ, alpha_CC, occ_CC, alphafound
            ) = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 10))
        axes = self.figure.subplots(2, 2)

        pos_features = (
            np.zeros(len(pos)) if reference[0] == 0
            else np.asarray(pos) / reference[0]
        )
        neg_features = (
            np.zeros(len(neg)) if reference[1] == 0
            else np.asarray(neg) / reference[1]
        )
        all_features = (
            np.zeros(len(pos_neg_sum)) if reference[2] == 0
            else np.asarray(pos_neg_sum) / reference[2]
        )

        axes[0, 0].plot(
            alphas, pos_features, "o", color="green", label="Positive features"
        )
        axes[0, 0].plot(
            alphas, neg_features, "s", markersize=5,
            color="red", label="Negative features"
        )
        axes[0, 0].plot(
            alphas, all_features, "^", color="k", label="All features"
        )
        axes[0, 0].set_xlim(np.min(alphas) * 0.95, np.max(alphas) * 1.05)
        axes[0, 0].set_xlabel("Alpha value = 1/occupancy")
        axes[0, 0].set_ylabel("Normalized\ndifference map signal")

        axes[0, 1].plot(
            occupancies, pos_features, "o", color="green", label="Positive features"
        )
        axes[0, 1].plot(
            occupancies, neg_features, "s", markersize=5,
            color="red", label="Negative features"
        )
        axes[0, 1].plot(
            occupancies, all_features, "^", color="k", label="All features"
        )
        axes[0, 1].set_xlim(
            np.min(occupancies) * 0.95, np.max(occupancies) * 1.05
        )
        axes[0, 1].set_xlabel("Triggered state occupancy")
        axes[0, 1].set_ylabel("Normalized\ndifference map signal")

        axes[1, 0].plot(
            alphas, pearsonCC, "X", color="blue", label="Pearson CC"
        )
        axes[1, 0].set_xlim(np.min(alphas) * 0.95, np.max(alphas) * 1.05)
        axes[1, 0].set_ylabel("Pearson CC")
        axes[1, 0].set_xlabel("Alpha value = 1/occupancy")

        axes[1, 1].plot(
            occupancies, pearsonCC, "X", color="blue", label="Pearson CC"
        )
        axes[1, 1].set_xlim(
            np.min(occupancies) * 0.95, np.max(occupancies) * 1.05
        )
        axes[1, 1].set_xlabel("Triggered state occupancy")
        axes[1, 1].set_ylabel("Pearson CC")

        if alphafound:
            axes[0, 0].set_title(
                "Alpha determination", fontsize="medium", fontweight="bold"
            )
            axes[0, 1].set_title(
                "Occupancy determination", fontsize="medium", fontweight="bold"
            )
            ymax = 1 if reference[2] == 0 else np.max(pos_neg_sum / reference[2])

            axes[0, 0].vlines(
                alpha, ymin=0, ymax=ymax, color="magenta", linestyles="dashed"
            )
            axes[0, 1].vlines(
                occ, ymin=0, ymax=ymax, color="magenta", linestyles="dashed"
            )
            axes[1, 0].vlines(
                alpha_CC, ymin=0, ymax=np.max(pearsonCC),
                color="magenta", linestyles="dashed"
            )
            axes[1, 1].vlines(
                occ_CC, ymin=0, ymax=np.max(pearsonCC),
                color="magenta", linestyles="dashed"
            )
        else:
            axes[0, 0].set_title(
                "Alpha determination IMPOSSIBLE",
                fontsize="medium",
                fontweight="bold",
            )
            axes[0, 0].text(
                np.min(alphas), 0.5,
                "no peaks found in at least one of the maps\n for the selected residues"
            )
            axes[0, 1].set_title(
                "Occupancy determination IMPOSSIBLE",
                fontsize="medium",
                fontweight="bold",
            )
            axes[0, 1].text(
                np.min(occupancies), 0.5,
                "no peaks found in at least one of the maps\n for the selected residues"
            )

        self._add_right_legend(axes.flatten(), fontsize="small")
        self.figure.subplots_adjust(
            hspace=0.25, wspace=0.8, left=0.09, top=0.86, bottom=0.16
        )
        return self.figure

    def plot_Fextrsigmas(self, map_type, pickle_file="Fextr_binstats.pickle"):
        """Plot extrapolated structure-factor values and sigmas."""

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        records = [record for record in records if record[2] == map_type]
        if not records:
            return None

        mn, mx = 0, 0
        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        for record in records:
            occ, _, _, bin_res_cent_lst, fextr_data_lst, fextr_sigmas_lst, _, _ = record
            color_data = cm.Reds(int(np.log(1 / occ) * 100))
            color_sigma = cm.Blues(int(np.log(1 / occ) * 100))

            ax0.plot(
                bin_res_cent_lst, fextr_data_lst, marker=".",
                color=color_data, label="%s, occ = %.3f" % (map_type, occ)
            )
            ax1.plot(
                bin_res_cent_lst, fextr_sigmas_lst, marker="x",
                linestyle="--", color=color_sigma,
                label="sig(%s), occ = %.3f" % (map_type, occ)
            )

            mn = min(mn, min(fextr_data_lst[1:]), min(fextr_sigmas_lst[1:]))
            mx = max(mx, max(fextr_data_lst[1:]), max(fextr_sigmas_lst[1:]))

        ax0.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax0.set_xlabel("Resolution (A)")
        ax0.set_ylabel("ESFAs", color="tab:red")
        ax0.set_ylim(mn, mx)
        ax1.set_ylim(mn, mx)
        ax1.set_ylabel("sig(ESFAs)", color="tab:blue")

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "%s for high resolution reflections" % map_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_FoFosigmas(self, pickle_file="Fextr_binstats.pickle"):
        """Plot FoFo values and sigmas."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                _, FoFo_type, _, bin_res_cent_lst, _, _,
                fdif_data_lst, fdif_sigmas_lst
            ) = pickle.load(stats_file)

        mn = min(0, min(fdif_data_lst[1:]), min(fdif_sigmas_lst[1:]))
        mx = max(0, max(fdif_data_lst[1:]), max(fdif_sigmas_lst[1:]))

        self.figure = Figure(figsize=(10, 5))
        ax0 = self.figure.add_subplot(111)
        ax1 = ax0.twinx()

        ax0.plot(
            bin_res_cent_lst, fdif_data_lst, marker=".",
            color="tab:red", label=FoFo_type
        )
        ax1.plot(
            bin_res_cent_lst, fdif_sigmas_lst, marker="x",
            linestyle="--", color="tab:blue", label="sig(%s)" % FoFo_type
        )

        ax0.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax0.set_xlabel("Resolution (A)")
        ax0.set_ylabel(FoFo_type, color="tab:red")
        ax1.set_ylabel("sig(%s)" % FoFo_type, color="tab:blue")
        ax0.set_ylim(mn, mx)
        ax1.set_ylim(mn, mx)

        self._add_right_legend([ax0, ax1], fontsize="small")

        ax0.set_title(
            "%s for high resolution reflections" % FoFo_type,
            fontsize="medium",
            fontweight="bold",
            pad=12
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    # Occupancy tab plots

    def plot_FsigF(self, pickle_file):
        """Plot <F/sig(F)> for the selected occupancy and map type."""

        prefix = get_name(pickle_file)
        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            bin_res_cent_lst, f_sigf_lst, s, l, ids, idl = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1 = self.figure.add_subplot(111)

        f_sigf_lst = np.asarray(f_sigf_lst)
        bin_res_cent_lst = np.asarray(bin_res_cent_lst)
        s = np.full((len(f_sigf_lst), 1), 0.8)
        l = np.full((len(f_sigf_lst), 1), 1.2)

        ax1.plot(
            bin_res_cent_lst, f_sigf_lst,
            marker=".", label="<F/sig(F)>", color="red"
        )
        ax1.plot(
            bin_res_cent_lst, s, linestyle=":",
            label="<F/sig(F)> = 0.8", color="blue"
        )
        ax1.plot(
            bin_res_cent_lst, l, linestyle=":",
            label="<F/sig(F)> = 1.2", color="green"
        )
        ax1.plot(
            [ids], [0.8], marker="s", markersize=3,
            color="blue", label="estimation: %.2f A" % ids
        )
        ax1.plot(
            [idl], [1.2], marker="^", markersize=5,
            color="green", label="estimation: %.2f A" % idl
        )

        ax1.set_xlabel("Resolution (A)")
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylabel("<F/sig(F)>")

        self._add_right_legend(ax1, fontsize="small")

        ax1.set_title(
            "%s: <F/sig(F)> for high resolution reflections" % prefix,
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )
        self.figure.subplots_adjust(left=0.09, top=0.86, bottom=0.16)
        return self.figure

    def plot_negativereflections(self, pickle_file):
        """Plot negative ESFAs and completeness for one occupancy."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            (
                bin_res_cent_lst, neg_lst, neg_percent_lst,
                comp_lst, comp_true_lst, s
            ) = pickle.load(stats_file)

        self.figure = Figure(figsize=(10, 5))
        ax1, ax3 = self.figure.subplots(1, 2)

        ax1.plot(
            bin_res_cent_lst, neg_lst,
            marker=".", label="# Neg. ESFAs", color="red"
        )
        ax1.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax1.set_ylim(0, np.max(neg_lst))
        ax1.set_xlabel("Resolution (A)")
        ax1.set_ylabel("Absolute number of negative ESFAs", color="red")
        ax1.set_title(
            "Negative ESFAs for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12,
        )

        ax2 = ax1.twinx()
        ax2.plot(
            bin_res_cent_lst, neg_percent_lst,
            marker="s", markersize=3, label="% Neg. ESFAs", color="blue"
        )
        ax2.set_ylim(0, 100)
        ax2.set_ylabel("Percentage of negative ESFAs (%)", color="blue")

        s = np.full(len(bin_res_cent_lst), 90)
        ax3.plot(
            bin_res_cent_lst, comp_lst,
            marker=".", label="Completeness", color="red"
        )
        ax3.plot(
            bin_res_cent_lst, comp_true_lst,
            marker="s", markersize=3, label="True completeness", color="blue"
        )
        ax3.plot(
            bin_res_cent_lst, s,
            linestyle=":", label="90 (%) Completeness", color="green"
        )
        ax3.set_xlim(np.max(bin_res_cent_lst[1:]), np.min(bin_res_cent_lst[1:]))
        ax3.set_ylim(0, 100)
        ax3.set_xlabel("Resolution (A)")
        ax3.set_ylabel("Completeness (%)")
        ax3.set_title(
            "Completeness for high resolution reflections",
            fontsize="medium",
            fontweight="bold",
            pad=12
        )

        self._add_right_legend([ax1, ax2, ax3], fontsize="small")
        self.figure.subplots_adjust(
            left=0.09, top=0.86, bottom=0.16, wspace=0.8
        )
        return self.figure

    @staticmethod
    def make_colormap(seq):
        """Create the custom blue-white-red DDM colormap."""

        seq = [(None,) * 3, 0.0] + list(seq) + [1.0, (None,) * 3]
        cdict = {"red": [], "green": [], "blue": []}

        for i, item in enumerate(seq):
            if isinstance(item, float):
                r1, g1, b1 = seq[i - 1]
                r2, g2, b2 = seq[i + 1]
                cdict["red"].append([item, r1, r2])
                cdict["green"].append([item, g1, g2])
                cdict["blue"].append([item, b1, b2])

        return mcolors.LinearSegmentedColormap("CustomMap", cdict)

    def plot_ddm(self, pickle_file, scale=None):
        """Plot the distance-difference matrix for each chain."""

        if not os.path.isfile(pickle_file):
            return None

        with open(pickle_file, "rb") as stats_file:
            records = []
            while True:
                try:
                    records.append(pickle.load(stats_file))
                except EOFError:
                    break

        if not records:
            return None

        chains = list(dict.fromkeys(record[0] for record in records))
        num_chains = len(chains)
        n_cols = 1 if num_chains == 1 else 2
        n_rows = int(math.ceil(num_chains / n_cols))

        if scale is None:
            scale = max(
                max(np.max(record[1]), abs(np.min(record[1])))
                for record in records
            )

        if n_rows == n_cols == 1:
            self.figure = Figure(figsize=(10, 10), tight_layout=True)
        else:
            self.figure = Figure(
                figsize=(10 * n_rows, 5 * n_cols),
                tight_layout=True,
            )

        axs = self.figure.subplots(n_rows, n_cols, squeeze=False)
        c = mcolors.ColorConverter().to_rgb
        rvb = self.make_colormap([
            c("blue"), c("white"), 0.40, c("white"),
            0.60, c("white"), c("red")
        ])

        col, row, old_chain_id = -1, -1, None

        for ID, ddm_residue, seq_info_unique in records:
            if ID != old_chain_id:
                if col == 0:
                    col = 1
                else:
                    col = 0
                    row += 1

            mask = np.zeros_like(ddm_residue, dtype=bool)
            mask[np.triu_indices_from(mask)] = True
            FINAL2 = np.ma.array(ddm_residue, mask=mask)

            tick_jump = max(1, int(np.round(len(seq_info_unique) / 15, 0)))
            seq_ticks = seq_info_unique[0::tick_jump]
            tick_pos = [x * tick_jump for x in range(len(seq_ticks))]

            img = axs[row, col].imshow(
                FINAL2, cmap=rvb, vmin=-scale, vmax=scale
            )
            axs[row, col].set_xticks(tick_pos)
            axs[row, col].set_xticklabels(seq_ticks)

            for tick in axs[row, col].get_xticklabels():
                tick.set_rotation(90)

            axs[row, col].set_yticks(tick_pos)
            axs[row, col].set_yticklabels(seq_ticks)
            axs[row, col].set_title(
                "Chain %s" % ID, fontsize="medium", fontweight="bold"
            )
            axs[row, col].set_xlabel("Residues")
            axs[row, col].set_ylabel("Residues")
            axs[row, col].spines["top"].set_visible(False)
            axs[row, col].spines["right"].set_visible(False)
            self.figure.colorbar(
                img, ax=axs[row, col], fraction=0.046, pad=0.04
            )

            old_chain_id = ID

        return self.figure

    # Plot dispatch

    def create_main_plot(self, pickle_file, map_type=None):
        """Select the appropriate Main-tab plot from its filename."""

        filename = os.path.basename(pickle_file)

        if filename == "Riso_CCiso.pickle":
            return self.plot_Riso_CCiso(pickle_file)
        if filename == "q_estimation.pickle":
            return self.plot_q_estimation(pickle_file)
        if filename == "k_estimation.pickle":
            return self.plot_k_estimation(pickle_file)
        if filename == "Fextr_negative.pickle":
            if map_type is None:
                raise ValueError("map_type is required for Fextr_negative.pickle")
            return self.plot_Neg_Pos_reflections(map_type, pickle_file)
        if filename == "Fextr_binstats.pickle":
            if map_type is None:
                return self.plot_FoFosigmas(pickle_file)
            return self.plot_Fextrsigmas(map_type, pickle_file)
        if filename.startswith("alpha_occupancy_determination_"):
            if map_type is None:
                map_type = filename[
                    len("alpha_occupancy_determination_"):-len(".pickle")
                ]
            return self.plot_alpha_occupancy_determination(map_type, pickle_file)

        suffix = "_refinement_R-factors_per_alpha.pickle"
        if filename.endswith(suffix):
            if map_type is None:
                map_type = filename[:-len(suffix)]
            return self.plot_refinement_Rfactors_per_alpha(map_type, pickle_file)

        raise ValueError("Unsupported Main-tab plot file: %s" % filename)

    def create_occupancy_plot(self, pickle_file):
        """Select the occupancy-tab plot using the legacy filename rules."""

        filename = os.path.basename(pickle_file)
        if "negative_reflections" in filename:
            return self.plot_negativereflections(pickle_file)
        if filename.startswith("ddm_"):
            return self.plot_ddm(pickle_file)
        return self.plot_FsigF(pickle_file)
