import copy
import functools
import glob
import re
from typing import Optional
import yaml

import awkward as ak
import numpy as np  # noqa: F401  (available in cut strings, e.g. "{scEnergy} / np.cosh({eta})")

# `{field}` placeholders in cut strings. A field name contains no braces (and no
# `&`/`|`), so two fields in one expression without an operator in between, e.g.
# "{ecalIso} < 9 + 0.02*{pt}", are still replaced separately.
CUT_FIELD_RE = r"{([^{}&|]*)}"


def is_hlt_object(obj_name: str) -> bool:
    """True for HLT objects: nano collections named `hlt*` (hltMuon,
    hltElectron, ...).
    """
    return obj_name.split(":")[0].startswith("hlt")


def is_trigger_object(obj_name: str) -> bool:
    """True for trigger (test) objects, L1 or HLT, as opposed to gen/reference objects.

    L1 objects are recognised by "L1" in the name (nano L1* collections).
    """
    return ("L1" in obj_name) or is_hlt_object(obj_name)


def is_offline_object(obj_name: str) -> bool:
    """True for offline (MINIAOD) objects: nano collections named `off*` (offMuon,
    offElectron, offAK4PuppiJet, ...; L1TMLHackathon customiseP2NanoOffline).
    """
    return obj_name.split(":")[0].startswith("off")


def is_nano_object(obj_name: str) -> bool:
    """True for the reconstructed nano objects (L1*, hlt*, off*): their records are
    zipped and their field names are kept as configured.
    """
    return is_trigger_object(obj_name) or is_offline_object(obj_name)


def object_level(obj_name: str) -> str:
    """Level of one object: "HLT" (hlt*), "Offline" (off*), else "L1"."""
    if is_hlt_object(obj_name):
        return "HLT"
    if is_offline_object(obj_name):
        return "Offline"
    return "L1"


def trigger_level(obj_names) -> str:
    """Level of a set of objects for axis labels.

    "L1", "HLT", "Offline", or the levels present joined in this order if mixed
    ("L1/HLT", "L1/HLT/Offline", ...).

    Objects that are neither HLT nor offline objects count as L1 (the default of all
    existing plots).
    """
    if isinstance(obj_names, str):
        obj_names = [obj_names]
    levels = {object_level(str(x)) for x in obj_names}
    return "/".join(lvl for lvl in ("L1", "HLT", "Offline") if lvl in levels) or "L1"


@functools.lru_cache(maxsize=None)
def _load_object_configs(version: str) -> dict:
    """Parses and merges the object configs of `version` once per run."""
    nano_obj_configs: dict[str, dict] = {}
    config_path = f"configs/{version}/objects/*.y*ml"
    config_files = glob.glob(config_path)

    for config in config_files:
        with open(config, "r") as f:
            _conf_dict = yaml.safe_load(f)
        for name, conf in _conf_dict.items():
            nano_obj_configs[name] = _merge_object_config(
                nano_obj_configs.get(name), conf
            )
    return nano_obj_configs


def _merge_object_config(old: Optional[dict], new: dict) -> dict:
    """An object defined in several files of a version: the `ids` of all files are
    kept (a later file adds ids; an id name defined twice is taken from the later
    file), the other parameters are those of the later file where both set them.
    E.g. a generated file can add ids to an object defined by hand elsewhere
    (configs/V50nano/objects/hlt_menu_generated.yaml).
    """
    if old is None:
        return new
    merged = old | new
    merged["ids"] = (old.get("ids") or {}) | (new.get("ids") or {})
    return merged


class Object:
    """This class represents a physics object.

    The objects are configurable under `configs/<version>/objects`.

    Attributes:
        eta_ranges: ranges with different cuts/quality criteria
        cuts: the cuts to be applied in the different eta ranges
        version: version of the menu
    """

    def __init__(
        self,
        object_key: str,
        version: str,
    ) -> None:
        """Initializes an Object loading the parameters from the
           corresponding config file.

        Args:
            object_key: object/id specifier of the form l1_object:id[:eta_range]
            version: version of the menu
        """
        self.object_key = object_key
        self.version = version
        self._nano_obj  # fail early if no config can be found

    def __str__(self) -> str:
        return f"{self.nano_obj_name}:{self.obj_id_name}:{self.eta_range}"

    @property
    def nano_obj_name(self) -> str:
        return self.object_key.split(":")[0]

    @property
    def obj_id_name(self) -> str:
        return self.object_key.split(":")[1]

    @property
    def eta_range(self) -> str:
        """If an eta range other than "inclusive" is specified, a cut to that
        range is added to `cuts`.

        Returns:
            eta_range_key: `barrel`/`endcap`/`overlap`/`forward`/`inclusive`
        """
        try:
            eta_range_key = self.object_key.split(":")[2]
        except IndexError:
            eta_range_key = "inclusive"
        if eta_range_key not in self.eta_ranges.keys():
            raise ValueError(
                f"`eta` range specifier `{eta_range_key}` not "
                f"found in object definition of {self.nano_obj_name}!"
            )
        return eta_range_key

    @property
    def _nano_obj(self) -> dict[str, dict]:
        """
        Loads all object configuration files from self.version,
        merges them and returns the configuration of self.nano_obj_name.

        Returns:
            nano_obj_configs: dictionary containing the object parameters and ids
            or None if no configuration is found.
        """
        nano_obj_configs = _load_object_configs(self.version)

        try:
            # Deep copy: `cuts` and `eta_ranges` modify the dict they are given.
            return copy.deepcopy(nano_obj_configs[self.nano_obj_name])
        except KeyError:
            raise FileNotFoundError(
                f"No config file found for {self.nano_obj_name}:{self.obj_id_name}!"
            )

    def _get_object_default_params(self) -> dict:
        """Get default paramters of the object.

        Returns:
            default_object_params: dict contianing all parameters of the nano
            object except ids.
        """
        default_object_params = {x: y for x, y in self._nano_obj.items() if x != "ids"}
        return default_object_params

    def _get_object_id_params(self) -> dict:
        """Get the specific parameters specified in the object id.

        Returns:
            id_params: parameters specifically definied for the object id.
        """
        id_params = self._nano_obj["ids"][self.obj_id_name]
        return id_params

    @property
    def _object_params(self) -> dict:
        """
        Returns:
            object_parameters: Parameters of the objects as a dict where
            defaults are overwritten if id specific params are configured.
        """
        defaults = self._get_object_default_params()
        id_specific = self._get_object_id_params()
        object_parameters = defaults | id_specific
        return object_parameters

    @property
    def match_dR(self) -> float:
        return self._object_params["match_dR"]

    @property
    def plot_label(self) -> str:
        """Legend label from the object config.

        L1 objects get an "L1 " prefix (unless the label already starts with "L1") and
        offline objects an "Offline " prefix, so that L1, HLT and offline objects can be
        told apart.
        """
        label = self._object_params["label"]
        if self.nano_obj_name.startswith("L1") and not label.startswith("L1"):
            label = "L1 " + label
        if is_offline_object(self.nano_obj_name) and not label.startswith("Offline"):
            label = "Offline " + label
        return label

    def get_scaling_object(self, eta_range: str) -> str:
        """
        This enables the definition of an object/id which uses
        the scalings from a different object.
        """
        if "use_scalings_from_object" in self._object_params:
            return self._object_params["use_scalings_from_object"]
        return str(self).replace("inclusive", eta_range)

    @property
    def eta_ranges(self) -> dict[str, tuple[float, float]]:
        _eta_ranges = {}
        if "eta_ranges" in self._object_params.keys():
            _eta_ranges = self._object_params["eta_ranges"]
        if "inclusive" not in _eta_ranges:
            _eta_ranges["inclusive"] = [0, 7]
        return _eta_ranges

    @property
    def cuts(self) -> Optional[dict[str, list[str]]]:
        _cuts = {}
        if "cuts" in self._object_params.keys():
            _cuts = self._object_params["cuts"]
        if self.eta_range != "inclusive":
            # if a region other than inclusive is specified an eta cut
            eta_min = self.eta_ranges[self.eta_range][0]
            eta_max = self.eta_ranges[self.eta_range][1]
            global_eta_cut = (
                f"((abs({{eta}}) > {eta_min}) & (abs({{eta}}) < {eta_max}))"
            )
            try:
                _cuts["inclusive"].append(global_eta_cut)
            except KeyError:
                _cuts["inclusive"] = [global_eta_cut]
        return _cuts


def compute_selection_mask_for_object_cuts(obj: Object, ak_array: ak.Array) -> ak.Array:
    """Compute selection mask for object cuts on array

    obj: Object that specifies the cuts to be applied
    ak_array: array on which the selection is evaluated

    Returns:
        sel: boolean selection mask for entries passing all cuts form obj
    """
    # Initialize mask with True everywhere
    sel = ak.ones_like(ak_array[ak_array.fields[0]]) > 0

    # If no cut are specified in object return true everywhere
    if not obj.cuts:
        return sel

    ## add fake eta
    if "eta" not in ak_array.fields:
        ak_array["eta"] = 0

    for range_i, range_cuts in obj.cuts.items():
        # Initialize temporary mask (for rangei) with True everywhere
        _sel = ak.ones_like(ak_array[ak_array.fields[0]]) > 0
        for cut in range_cuts:
            cut = re.sub(CUT_FIELD_RE, r"ak_array['\1']", cut)
            eta_sel = (abs(ak_array["eta"]) >= obj.eta_ranges[range_i][0]) & (
                abs(ak_array["eta"]) < obj.eta_ranges[range_i][1]
            )
            _sel = _sel & (eval(cut) + ~eta_sel)
        # apply OR logic
        sel = sel & _sel
    return sel


if __name__ == "__main__":
    x = Object("tkElectron:Iso", "V29")
    x = Object("caloJet:default", "V29")
    print(x)
    print(x.match_dR)
    print(x.plot_label)
    print(x.eta_ranges)
    print(x.cuts)
