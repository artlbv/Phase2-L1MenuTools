from typing import Any, Optional

from menu_tools.object_performance.split import SplitConfig
from menu_tools.utils.config import BasePlotConfig
from menu_tools.utils.objects import Object


class PerformancePlotConfig(BasePlotConfig):
    def __init__(
        self,
        cfg: dict[str, Any],
        name: Optional[str] = None,
        config_version: Optional[str] = None,
        override_version: Optional[str] = None,
    ) -> None:
        super().__init__(cfg, name)
        self._config_version = config_version
        self._override_version = override_version

    @property
    def iso_vs_eff_plot(self):
        try:
            return self._cfg["iso_vs_efficiency"]
        except KeyError:
            return False

    @property
    def reference_object(self):
        return self._cfg["reference_object"]["object"]

    @property
    def reference_event_cuts(self):
        try:
            return self._cfg["reference_object"]["cuts"]["event"]
        except KeyError:
            return []

    @property
    def reference_object_cuts(self):
        try:
            return self._cfg["reference_object"]["cuts"]["object"]
        except KeyError:
            return []

    @property
    def reference_trafo(self) -> Optional[str]:
        try:
            return self._cfg["reference_object"]["trafo"]
        except KeyError:
            return None

    @property
    def reference_label(self) -> str:
        try:
            return self._cfg["reference_object"]["label"]
        except KeyError:
            raise KeyError("No label defined for reference object in {self.plot_name}!")

    @property
    def test_objects(self) -> dict[str, Any]:
        # Parse to detect faulty config
        if not all([":" in x for x in self._cfg["test_objects"]]):
            raise ValueError(f"Misconfigured obj:id key in {self.plot_name}!")

        return self._cfg["test_objects"]

        # DEPRECATED
        # test_obj = {
        #     x: {"base_obj": x.split(":")[0], "id": x.split(":")[1], "x_arg": x_arg}
        #     for x, x_arg in self._cfg["test_objects"].items()
        # }

        # return test_obj

    @property
    def matching(self):
        try:
            return self._cfg["match_test_to_ref"]
        except KeyError:
            return False

    @property
    def matching_and_threshold(self) -> bool:
        """Compute combined matching + threshold (trigger) efficiencies.

        If set, the denominator of the efficiency contains *all* reference
        objects (not only the ones matched to a test object), while the
        numerator contains the reference objects matched to a test object
        passing the threshold. Only effective for `match_test_to_ref: True`.
        """
        try:
            return bool(self._cfg["matching_and_threshold"])
        except KeyError:
            return False

    @property
    def threshold_field(self) -> Optional[str]:
        """Test-object field the threshold is applied to, if it differs from
        the plotted x_arg (e.g. `threshold_field: "pt"` with x_arg "eta" for a
        trigger efficiency vs eta). Default: None, i.e. the test x_arg."""
        field = self._cfg.get("threshold_field")
        return field.lower() if field else None

    @property
    def l1_seed(self) -> Optional[list[dict[str, Any]]]:
        """Optional L1 seed requirement(s) for HLT test objects.

        For the combined L1 x HLT efficiency (docs/object-performance.md). Either one
        `l1_seed` block or a list `l1_seeds` of named blocks (one set of curves per
        seed, e.g. to compare seed options). Normalised to a list of
            {"name": str | None,             # None for the single `l1_seed` block
             "objects": [{"object": str, "threshold": float | {region: float},
                          "match_dR": float | None}, ...],   # OR of these L1 conditions
             "apply_to": list[str] | None,     # None: all hlt* test objects
             "label": str | None,
             "curves": list[str],              # subset of ["seed", "combined"]
             "style": dict}                    # matplotlib kwargs of the seed's curves
        The single-object shorthand (`object` / `threshold` / `match_dR` at the top
        level of a block) is converted to a one-element `objects` list. None if no
        seed is set.
        """
        single, multi = self._cfg.get("l1_seed"), self._cfg.get("l1_seeds")
        if single and multi:
            raise ValueError(f"{self.plot_name}: give either `l1_seed` or `l1_seeds`")
        if single:
            return [self._norm_l1_seed_block(single, None)]
        if not multi:
            return None
        blocks = []
        for b in multi:
            if not b.get("name") or ":" in str(b["name"]):
                raise ValueError(
                    f"l1_seeds of {self.plot_name}: every seed needs a `name` without ':'"
                )
            blocks.append(self._norm_l1_seed_block(b, str(b["name"])))
        names = [b["name"] for b in blocks]
        if len(set(names)) != len(names):
            raise ValueError(f"l1_seeds of {self.plot_name}: duplicate names {names}")
        return blocks

    def _norm_l1_seed_block(self, block: dict, name: Optional[str]) -> dict[str, Any]:
        if "objects" in block:
            if any(k in block for k in ("object", "threshold", "match_dR")):
                raise ValueError(
                    f"l1_seed of {self.plot_name}: give either `objects` or "
                    "`object`/`threshold`"
                )
            objects = block["objects"]
        else:
            objects = [
                {k: block[k] for k in ("object", "threshold", "match_dR") if k in block}
            ]
        norm = []
        for o in objects:
            if "object" not in o or "threshold" not in o:
                raise ValueError(
                    f"l1_seed of {self.plot_name}: each seed object needs `object` and "
                    "`threshold`"
                )
            if o["object"].count(":") < 1:
                raise ValueError(
                    f"l1_seed of {self.plot_name}: misconfigured obj:id key "
                    f"{o['object']}"
                )
            norm.append(
                {
                    "object": o["object"],
                    "threshold": o["threshold"],
                    "match_dR": o.get("match_dR"),
                }
            )
        apply_to = block.get("apply_to")
        if isinstance(apply_to, str):
            apply_to = [apply_to]
        curves = block.get("curves", ["seed", "combined"])
        if isinstance(curves, str):
            curves = [curves]
        if not set(curves) <= {"seed", "combined"} or not curves:
            raise ValueError(
                f"l1_seed of {self.plot_name}: curves must be a subset of "
                f"[seed, combined], got {curves}"
            )
        return {
            "name": name,
            "objects": norm,
            "apply_to": apply_to,
            "label": block.get("label"),
            "curves": list(curves),
            "style": dict(block.get("style", {})),
        }

    @property
    def reference_all_objects(self) -> bool:
        """`reference_object.all_objects: True`: every reference object passing the
        `object` cuts counts (e.g. both muons of DY), not only the leading one; the
        `event` cuts are then applied per object."""
        return bool(self._cfg["reference_object"].get("all_objects", False))

    @property
    def reference_match_to(self) -> Optional[dict[str, Any]]:
        """`reference_object.match_to`: keep only reference objects within `dR` of an
        object of another collection passing `cuts` (e.g. offline muons matched to
        prompt generator muons). {"object": str, "cuts": list[str], "dR": float}."""
        m = self._cfg["reference_object"].get("match_to")
        if not m:
            return None
        if "object" not in m or "dR" not in m:
            raise ValueError(
                f"reference_object.match_to of {self.plot_name} needs `object` and `dR`"
            )
        return {"object": m["object"], "cuts": list(m.get("cuts", [])), "dR": float(m["dR"])}

    @property
    def ratio(self) -> Optional[dict[str, Any]]:
        """Optional lower ratio panel of a turn-on: `ratio: {to: <curve key>,
        curves: [<curve keys>] (default: all others), min_eff: <mask bins where the
        `to` curve is below>, ylim: [lo, hi], label: str}`."""
        r = self._cfg.get("ratio")
        if not r:
            return None
        if "to" not in r:
            raise ValueError(f"ratio of {self.plot_name} needs `to` (a curve key)")
        return {
            "to": r["to"],
            "curves": r.get("curves"),
            "min_eff": float(r.get("min_eff", 0.0)),
            "ylim": r.get("ylim"),
            "label": r.get("label", "Ratio"),
        }

    @property
    def split_by(self) -> Optional[SplitConfig]:
        """Optional `split_by` block: efficiencies (and resolutions) split by
        categories of a reference field (see `menu_tools.object_performance.split`).
        None if not set."""
        block = self._cfg.get("split_by")
        if not block:
            return None
        return SplitConfig(block, self.plot_name)

    @property
    def reference_field(self):
        field = self._cfg["reference_object"]["x_arg"]
        return field.lower()

    @property
    def compute_scalings(self) -> bool:
        return "scalings" in self._cfg.keys()

    @property
    def scaling_pct(self):
        return self._cfg["scalings"]["threshold"]

    @property
    def scaling_method(self):
        return self._cfg["scalings"]["method"]

    @property
    def xlabel(self):
        return self._cfg["xlabel"]

    @property
    def ylabel(self):
        return self._cfg["ylabel"]

    @property
    def version(self) -> str:
        if self._override_version:
            return self._override_version
        return super().version

    @property
    def version_for_objects(self) -> str:
        if self._override_version and self._config_version:
            return self._config_version
        return self.version

    @property
    def test_object_instances(self) -> list:
        test_objects = []

        for obj_key in self._cfg["test_objects"]:
            test_objects.append(Object(obj_key, self.version_for_objects))
        return test_objects
