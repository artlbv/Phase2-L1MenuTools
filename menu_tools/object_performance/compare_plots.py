import argparse
import os

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import yaml
import json

from menu_tools.object_performance.plotter import Plotter
from menu_tools.utils.plotting import add_watermark, cms_label_kwargs


plt.style.use(hep.style.CMS)


class ComparisonCentral(Plotter):
    def __init__(self, cfg_plots_path):
        with open(cfg_plots_path, "r") as f:
            self.cfg_plots = yaml.safe_load(f)
        for plot_name, cfg_plot in self.cfg_plots.items():
            self.plot_name = plot_name
        self.cfg = self.cfg_plots[self.plot_name]
        self.save_dir = self.cfg["save_dir"]
        # used by Plotter._create_new_plot for the CMS label
        self.pu_value = self.cfg.get("pu_value", 200)
        self.version = self.cfg.get("version", "")
        if not os.path.exists(self.save_dir):
            os.makedirs(self.save_dir)

    @property
    def _get_watermark(self):
        try:
            return self.cfg["watermark"]
        except KeyError:
            return " "

    @property
    def _get_files(self):
        try:
            return self.cfg["files"]
        except KeyError:
            print("You must specify the input files under the key 'files'!")

    def _get_plot(self, name):
        fname = open(name + ".json")
        dict_to_plot = json.load(fname)
        return dict_to_plot

    def _create_ratio_plot(self):
        fig, (ax, rax) = plt.subplots(
            2, 1, figsize=(10, 12), sharex=True,
            gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
        )
        hep.cms.label(ax=ax, **cms_label_kwargs(self.version, self.pu_value))
        return fig, ax, rax

    @staticmethod
    def _ratio(num: dict, den: dict, mode: str = "ratio"):
        """num / den (mode "ratio") or num - den (mode "difference") on the common bin centres
        (empty bins are not in the json), with the symmetrised efficiency errors propagated as
        uncorrelated."""
        xn, xd = np.round(num["xbins"], 6), np.round(den["xbins"], 6)
        x, i_n, i_d = np.intersect1d(xn, xd, return_indices=True)
        yn, yd = np.asarray(num["efficiency"], float)[i_n], np.asarray(den["efficiency"], float)[i_d]
        en = np.atleast_2d(np.asarray(num["efficiency_err"], float)).mean(axis=0)[i_n]
        ed = np.atleast_2d(np.asarray(den["efficiency_err"], float)).mean(axis=0)[i_d]
        if mode == "difference":
            r, err = yn - yd, np.hypot(en, ed)
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                r = yn / yd
                err = np.abs(r) * np.sqrt((en / yn) ** 2 + (ed / yd) ** 2)
        xerr = num["err_kwargs"].get("xerr")
        xerr = np.asarray(xerr, float)[i_n] if xerr is not None and np.ndim(xerr) else xerr
        return x, r, err, xerr

    def _style_plot(self, fig, ax, legend_loc="lower right"):
        ax.axhline(1, ls=":", c="k")
        ax.legend(
            loc=self.cfg.get("legend_loc", legend_loc),
            frameon=False,
            fontsize=self.cfg.get("legend_fontsize"),
        )
        ax.set_xlabel(rf"{self.cfg['xlabel']}")
        ylabel = self.cfg["ylabel"]
        ax.set_ylabel(rf"{ylabel}")
        ax.set_ylim(*self.cfg.get("ylim", [0.0, 1]))
        ax.tick_params(direction="in")
        fig.tight_layout()
        add_watermark(ax, self._get_watermark)

    def run(self):
        files = self._get_files
        # optional lower panel: `ratios: [{num: <files key>, den: <files key>}, ...]`, with
        # `ratio_mode` ("ratio": num / den, default; "difference": num - den), `ratio_label`
        # and `ratio_ylim`
        ratios = self.cfg.get("ratios", [])
        if ratios:
            fig, ax, rax = self._create_ratio_plot()
        else:
            fig, ax = self._create_new_plot()
        curves = {}
        for file in files:
            # the json basename is the key, or `file` if given (several objects of one json)
            fname = os.path.join(files[file]["dir"], files[file].get("file", file))
            test_object = files[file]["object"]
            dict_to_plot = self._get_plot(fname)

            label = dict_to_plot[test_object]["label"]
            if "label" in files[file]:
                label = files[file]["label"]

            # optional per-file overrides, e.g. {color: ..., marker: s, markerfacecolor: none}
            err_kwargs = {
                **dict_to_plot[test_object]["err_kwargs"],
                **files[file].get("err_kwargs", {}),
            }

            ax.errorbar(
                dict_to_plot[test_object]["xbins"],
                dict_to_plot[test_object]["efficiency"],
                yerr=dict_to_plot[test_object]["efficiency_err"],
                label=label,
                **err_kwargs,
            )
            curves[file] = {**dict_to_plot[test_object], "err_kwargs": err_kwargs}

        self._style_plot(fig, ax)
        if ratios:
            mode = self.cfg.get("ratio_mode", "ratio")
            for r in ratios:
                num, den = curves[r["num"]], curves[r["den"]]
                x, y, err, xerr = self._ratio(num, den, mode)
                kw = {k: v for k, v in num["err_kwargs"].items() if k != "xerr"}
                rax.errorbar(x, y, yerr=err, xerr=xerr, **kw)
            rax.axhline(0 if mode == "difference" else 1, ls="--", c="k", lw=1)
            rax.set_ylim(
                *self.cfg.get("ratio_ylim", [-0.2, 0.2] if mode == "difference" else [0.8, 1.2])
            )
            rax.set_ylabel(self.cfg.get("ratio_label", "ratio"), fontsize=18)
            rax.set_xlabel(rf"{self.cfg['xlabel']}")
            rax.tick_params(direction="in")
            ax.set_xlabel("")
        plt.savefig(f"{self.save_dir}/{self.plot_name}.png")
        plt.savefig(f"{self.save_dir}/{self.plot_name}.pdf")
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "cfg_plots",
        default="cfg_plots/version_comparison.yaml",
        help="Path of YAML file specifying the desired plots.",
    )
    args = parser.parse_args()

    plotter = ComparisonCentral(args.cfg_plots)
    plotter.run()
