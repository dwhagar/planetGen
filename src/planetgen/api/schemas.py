# planetgen/api/schemas.py

"""
Request bodies as Pydantic models (ADM.21).

Each write route validates its JSON body by handing it to `parse_body`
with the model for that route. The models are strict (a string is not a
number, a bool is not an int), refuse fields they don't name, and report
every problem at once: a failed body is a 400 whose `error` joins them
and whose `errors` lists `{"field", "message"}` for each, so a form can
mark every field in one round trip. The limits are the ones the routes
always had (`MAX_NAME_LENGTH` below and the rest).
"""

import re
from typing import Annotated, Any, Dict, List, Literal, Optional, Union

from pydantic import (
    BaseModel, ConfigDict, Field, StrictBool, StrictFloat, StrictInt, StrictStr, ValidationError, field_validator,
    model_validator,
)

from planetgen import tuning
from planetgen.admin import throttle
from planetgen.api.common import ApiError
from planetgen.db import store
from planetgen.generation import limits as generationLimits
from planetgen.population import facilities as facility_rules

MAX_NAME_LENGTH = 255
"""int: `sectors.name`/`star_systems.name` are VARCHAR(255)."""


MAX_SECTOR_EDGE_LY = 1e9
"""float: An upper bound on a sector's `edge_ly` -- far beyond any real
sector, well short of overflowing the unit conversion."""

SYSTEM_NAME_MAX_LENGTH = store.SYSTEM_NAME_MAX_LENGTH
"""int: A system's or star's name leaves room for its planets' numerals."""

Number = Annotated[float, Field(strict=True, allow_inf_nan=False)]
"""A JSON number: an int or a float, not a bool, not NaN or infinity."""


class Body(BaseModel):
    """Base of every request model: strict types, unknown fields refused."""

    model_config = ConfigDict(extra="forbid", strict=True)


def _field_name(location):
    """A Pydantic error's `loc` as one dotted name (`regenerate.num_orbits`, `fields.0.key`)."""
    return ".".join(str(part) for part in location)


def errors_of(exc):
    """`[{"field", "message"}]` for a Pydantic `ValidationError`, with the
    unknown and missing fields each folded into one line."""
    unknown, missing, found = [], [], []
    for error in exc.errors():
        field = _field_name(error["loc"])
        if error["type"] == "extra_forbidden":
            unknown.append(field)
        elif error["type"] == "missing":
            missing.append(field)
        elif error["type"] == "value_error":
            found.append({"field": field, "message": str(error["ctx"]["error"])})
        else:
            found.append({"field": field, "message": f"'{field}' is invalid: {error['msg']}"
                          if field else error["msg"]})
    out = []
    if unknown:
        out.append({"field": ", ".join(sorted(unknown)), "message": f"unrecognized field(s): {', '.join(sorted(unknown))}"})
    if missing:
        out.append({"field": ", ".join(sorted(missing)), "message": f"missing required field(s): {', '.join(sorted(missing))}"})
    return out + found


def parse_body(model, body, message=None):
    """
    `body` checked against `model`. Returns the model instance. `message`
    replaces the joined text of the problems (the sign-in routes answer
    every bad body the same way); `errors` still lists them.

    Raises:
        ApiError: 400, whose message joins every problem and whose
            `errors` lists each one.
    """
    try:
        return model.model_validate(body)
    except ValidationError as exc:
        problems = errors_of(exc)
        raise ApiError(message or "; ".join(problem["message"] for problem in problems), errors=problems) from None


def given(instance):
    """The fields the caller sent, as a plain dict."""
    return instance.model_dump(exclude_unset=True)


def _at_most(value, limit):
    """`value`, or a `ValueError` when it is longer than `limit` (a `None` passes)."""
    if value is not None and len(value) > limit:
        raise ValueError(f"'name' must be at most {limit} characters")
    return value


def _name(value):
    """`value` when it is not blank and at most `MAX_NAME_LENGTH` characters, else a `ValueError`: the check of the
    models with a required `name`."""
    if not value.strip():
        raise ValueError("'name' must be a non-empty string")
    return _at_most(value, MAX_NAME_LENGTH)


class SectorCreate(Body):
    """`POST /api/sectors`."""

    name: StrictStr
    edge_ly: Number = Field(gt=0, le=MAX_SECTOR_EDGE_LY)

    _check_name = field_validator("name")(_name)


class SectorUpdate(Body):
    """`PATCH /api/sectors/<id>`: any non-empty subset."""

    name: StrictStr = None
    edge_ly: Number = Field(default=None, gt=0, le=MAX_SECTOR_EDGE_LY)

    _check_name = field_validator("name")(_name)

    @model_validator(mode="after")
    def _something(self):
        """A body with no field in it changes nothing, so it is refused."""
        if not self.model_fields_set:
            raise ValueError("body must include at least one field to update")
        return self


class Rename(Body):
    """`PATCH /api/{stars,planets,moons}/<id>`: the new name, trimmed."""

    name: StrictStr

    @field_validator("name")
    @classmethod
    def _trim(cls, value):
        """The name with its ends trimmed and each run of whitespace inside it made one space; a blank one is
        refused."""
        if not value.strip():
            raise ValueError("'name' must be a non-empty string")
        return " ".join(value.split())


class SystemRename(Rename):
    """A star's or system's new name: shorter, so its planets' names fit."""

    @field_validator("name")
    @classmethod
    def _short(cls, value):
        """At most `SYSTEM_NAME_MAX_LENGTH` characters."""
        return _at_most(value, SYSTEM_NAME_MAX_LENGTH)


class BodyRename(Rename):
    """A planet's or moon's new name."""

    @field_validator("name")
    @classmethod
    def _short(cls, value):
        """At most `MAX_NAME_LENGTH` characters."""
        return _at_most(value, MAX_NAME_LENGTH)


class SystemRecipe(Body):
    """The recipe fields `POST /api/systems` and a regeneration take
    (`SystemConfig` minus its per-orbit `slots`); `None` lets the
    generator decide."""

    habitable_world: Optional[StrictBool] = None
    asteroid_belt: Optional[StrictBool] = None
    large_star: Optional[StrictBool] = None
    moons: Optional[StrictBool] = None
    max_planets: Optional[StrictBool] = None
    planets: Optional[StrictBool] = None
    intelligent_life: Optional[StrictBool] = None
    binary_system: Optional[StrictBool] = None
    wide_binary: Optional[StrictBool] = None
    star_type: Optional[StrictStr] = None
    name: Optional[StrictStr] = None
    age: Literal["young", "old", None] = None
    num_orbits: Optional[StrictInt] = Field(default=None, description="Unit: count of orbits (planets and belts), 1 and up.")
    stars: Optional[StrictInt] = Field(default=None, description="Unit: count of stars, 1 up to the cap; the system holds exactly this many.")
    max_stars: Optional[StrictInt] = Field(default=None, description="Unit: count of stars, 1 to 64; the cap on the star count drawn.")

    @field_validator("name")
    @classmethod
    def _recipe_name(cls, value):
        """A name given in the recipe has a character that is not white space, as a rename's does (`Rename`; a blank one ended the
        naming of the whole system, GEN.2054; an empty one is no name and draws one, as before), and is at most
        `SYSTEM_NAME_MAX_LENGTH` characters."""
        if value and not value.strip():
            raise ValueError("'name' has nothing but white space in it; send a name, or leave 'name' out to draw one")
        return _at_most(value, SYSTEM_NAME_MAX_LENGTH)

    @model_validator(mode="after")
    def _star_count(self):
        """The count and the cap as `planetgen system --stars --max-stars` judges them, in the same words (`run_system`)."""
        from planetgen.generation import run_system

        problem = run_system.max_stars_problem(self.max_stars) or run_system.stars_problem(
            self.stars, self.max_stars, self.binary_system, self.wide_binary)
        if problem:
            raise ValueError(problem)
        return self

    @field_validator("num_orbits")
    @classmethod
    def _orbits(cls, value):
        """`num_orbits`, when given, is from 1 to `generation.limits.MAX_NUM_ORBITS`."""
        if value is not None and not 0 < value <= generationLimits.MAX_NUM_ORBITS:
            raise ValueError(f"'num_orbits' must be a positive integer up to {generationLimits.MAX_NUM_ORBITS}, or null")
        return value


class SystemCreate(SystemRecipe):
    """`POST /api/systems`: a recipe, optionally placed in a sector."""

    sector_id: Optional[StrictStr] = Field(default=None, max_length=40)
    position: Optional[list[Number]] = Field(default=None, description="Unit: ly, the [x, y, z] offset from the sector's center.")

    @field_validator("position")
    @classmethod
    def _three(cls, value):
        """`position`, when given, is exactly three numbers."""
        if value is not None and len(value) != 3:
            raise ValueError("'position' must be three finite numbers (light-years from the sector's center)")
        return value

    @model_validator(mode="after")
    def _needs_sector(self):
        """A position is an offset from a sector's center, so it is refused without the sector."""
        if self.position is not None and self.sector_id is None:
            raise ValueError("'position' needs 'sector_id'")
        return self


class RegenerateRecipe(SystemRecipe):
    """A regeneration's recipe: it keeps the system's name."""

    @model_validator(mode="after")
    def _keeps_name(self):
        """A recipe that names the system is refused: a regeneration keeps the name."""
        if "name" in self.model_fields_set:
            raise ValueError("'regenerate' keeps the system's name; rename with 'name' instead")
        return self


class SystemPatch(Body):
    """`PATCH /api/systems/<id>`: a rename, a regeneration, or both."""

    name: StrictStr = None
    regenerate: RegenerateRecipe = None
    drop_facilities: StrictBool = False

    @field_validator("name")
    @classmethod
    def _system_name(cls, value):
        """The new name by `SystemRename`'s rules: trimmed, not blank and short enough."""
        return SystemRename.model_validate({"name": value}).name

    @model_validator(mode="after")
    def _something(self):
        """A body with neither `name` nor `regenerate` asks for nothing, so it is refused."""
        if "name" not in self.model_fields_set and "regenerate" not in self.model_fields_set:
            raise ValueError("send 'name', 'regenerate', or both")
        return self


class NeighborhoodRequest(Body):
    """`POST /api/sectors/<id>/generate-neighborhood` (every field optional)."""

    radius_ly: Optional[Number] = Field(default=None, gt=0, le=generationLimits.MAX_GENERATE_RADIUS_LY)
    estimate_only: StrictBool = False
    disregard_missing_data: StrictBool = False


class BlockGenerateRequest(Body):
    """`POST /api/galaxy/blocks/<key>/generate` (every field optional)."""

    estimate_only: StrictBool = False
    disregard_missing_data: StrictBool = False


class FacilityRatings(Body):
    """The ratings of a facility: a color word each (`green`, `yellow`, `red`), or `null` to clear one."""

    crime: Optional[StrictStr] = None
    housing: Optional[StrictStr] = None
    resources: Optional[StrictStr] = None
    maintenance: Optional[StrictStr] = None
    health: Optional[StrictStr] = None


FieldValue = Union[StrictBool, StrictInt, StrictFloat, StrictStr, None]
"""A value of a facility type's field (`population.facility_types.parse_value` checks it against the field)."""


class FacilityExtras(Body):
    """What a facility carries beyond its place (POP.10): shared by the create and change bodies."""

    type_id: Optional[StrictInt] = Field(default=None, description="Unit: id of a facility type.")
    affiliation_polity_id: Optional[StrictInt] = Field(default=None, description="Unit: id of a polity.")
    affiliation_name: Optional[StrictStr] = None
    ratings: Optional[FacilityRatings] = None
    ratings_note: Optional[StrictStr] = None
    fields: Optional[dict[str, FieldValue]] = Field(default=None, description="Unit: row-defined, each value in the unit its facility type field declares.")


class FacilityUpdate(FacilityExtras):
    """`PATCH /api/facilities/<id>`: its place never changes."""

    name: Optional[StrictStr] = None
    description: Optional[StrictStr] = Field(default=None, max_length=4000)

    @field_validator("name")
    @classmethod
    def _checked_name(cls, value):
        """A name, when one is given, by `_name`'s rules; `null` passes this check."""
        return None if value is None else _name(value)

    @model_validator(mode="after")
    def _something(self):
        """A body with no field in it changes nothing, so it is refused."""
        if not self.model_fields_set:
            raise ValueError("send at least one field to change")
        return self


class FacilityCreate(FacilityExtras):
    """`POST /api/facilities`."""

    name: StrictStr
    kind: StrictStr
    placement: StrictStr
    host_type: StrictStr
    host_id: StrictStr
    distance_km: Optional[Number] = Field(default=None, gt=0)
    phase_deg: Optional[Number] = None
    offset_ly: Optional[list[Number]] = None
    description: Optional[StrictStr] = Field(default=None, max_length=4000)

    _check_name = field_validator("name")(_name)

    @field_validator("kind")
    @classmethod
    def _kind(cls, value):
        """`kind` is one of `tuning.FACILITY_KINDS`."""
        if value not in tuning.FACILITY_KINDS:
            raise ValueError(f"'kind' must be one of: {', '.join(sorted(tuning.FACILITY_KINDS))}")
        return value

    @field_validator("placement")
    @classmethod
    def _placement(cls, value):
        """`placement` is one of `population.facilities.PLACEMENTS`."""
        if value not in facility_rules.PLACEMENTS:
            raise ValueError(f"'placement' must be one of: {', '.join(facility_rules.PLACEMENTS)}")
        return value

    @field_validator("host_type")
    @classmethod
    def _host_type(cls, value):
        """`host_type` is one of `population.facilities.HOST_TYPES`."""
        if value not in facility_rules.HOST_TYPES:
            raise ValueError(f"'host_type' must be one of: {', '.join(facility_rules.HOST_TYPES)}")
        return value

    @field_validator("offset_ly")
    @classmethod
    def _offset(cls, value):
        """`offset_ly`, when given, is exactly three numbers."""
        if value is not None and len(value) != 3:
            raise ValueError("'offset_ly' must be three finite numbers [x, y, z] in light-years")
        return value


class FacilityFieldCreate(Body):
    """One field of a facility type: `POST /api/facility-types/<id>/fields` and each entry of `fields` on a new
    type. The rules a value must keep (key shape, option lists, ranges) are `population.facility_types`'."""

    key: StrictStr
    label: StrictStr
    datatype: StrictStr
    unit: Optional[StrictStr] = None
    required: StrictBool = False
    min_value: Optional[Number] = Field(default=None, description="Unit: row-defined, the unit this field declares (`unit`).")
    max_value: Optional[Number] = Field(default=None, description="Unit: row-defined, the unit this field declares (`unit`).")
    choices: Optional[list[StrictStr]] = None
    default_text: Optional[StrictStr] = None
    sort_order: StrictInt = Field(default=0, description="Unit: index, the place in the list, 0 first.")


class FacilityFieldUpdate(Body):
    """`PATCH /api/facility-types/<id>/fields/<field_id>`: the key never changes."""

    label: Optional[StrictStr] = None
    datatype: Optional[StrictStr] = None
    unit: Optional[StrictStr] = None
    required: Optional[StrictBool] = None
    min_value: Optional[Number] = Field(default=None, description="Unit: row-defined, the unit this field declares (`unit`).")
    max_value: Optional[Number] = Field(default=None, description="Unit: row-defined, the unit this field declares (`unit`).")
    choices: Optional[list[StrictStr]] = None
    default_text: Optional[StrictStr] = None
    sort_order: Optional[StrictInt] = Field(default=None, description="Unit: index, the place in the list, 0 first.")

    @model_validator(mode="after")
    def _something(self):
        """A body with no field in it changes nothing, so it is refused."""
        if not self.model_fields_set:
            raise ValueError("send at least one field to change")
        return self


class FacilityTypeCreate(Body):
    """`POST /api/facility-types`."""

    name: StrictStr
    kind: StrictStr
    icon: Optional[StrictStr] = None
    description: Optional[StrictStr] = None
    sort_order: StrictInt = Field(default=0, description="Unit: index, the place in the list, 0 first.")
    active: StrictBool = True
    fields: list[FacilityFieldCreate] = Field(default_factory=list)


class FacilityTypeUpdate(Body):
    """`PATCH /api/facility-types/<id>`."""

    name: Optional[StrictStr] = None
    kind: Optional[StrictStr] = None
    icon: Optional[StrictStr] = None
    description: Optional[StrictStr] = None
    sort_order: Optional[StrictInt] = Field(default=None, description="Unit: index, the place in the list, 0 first.")
    active: Optional[StrictBool] = None

    @model_validator(mode="after")
    def _something(self):
        """A body with no field in it changes nothing, so it is refused."""
        if not self.model_fields_set:
            raise ValueError("send at least one field to change")
        return self


class DropFacilities(Body):
    """The optional body of a body delete or regeneration."""

    drop_facilities: StrictBool = False


class ChangeStar(Body):
    """`POST /api/systems/<id>/star`."""

    star_type: StrictStr
    drop_facilities: StrictBool = False


class Lenient(BaseModel):
    """Base of the sign-in and admin-account models: strict types, but
    unknown fields are ignored as these routes always did."""

    model_config = ConfigDict(extra="ignore", strict=True)


MAX_API_KEY_LIFETIME_DAYS = 3650
"""int: The longest an API key may be made to last (API.9)."""

MAX_API_KEY_LABEL_LENGTH = 128
"""int: The longest label an API key takes."""


class Login(Lenient):
    """`POST /api/auth/login`."""

    username: StrictStr
    password: StrictStr

    @field_validator("username")
    @classmethod
    def _username(cls, value):
        """The username trimmed; a blank one is refused in the words every bad sign-in body gets."""
        value = value.strip()
        if not value:
            raise ValueError("username and password are required")
        return value

    @field_validator("password")
    @classmethod
    def _password(cls, value):
        """The password as it was typed, never trimmed; an empty one is refused in the same words."""
        if not value:
            raise ValueError("username and password are required")
        return value


class LoginCode(Lenient):
    """`POST /api/auth/login/totp` (the sign-in page's `/login/code` posts it): the pending token and a code."""

    pending: StrictStr
    code: StrictStr

    @field_validator("code")
    @classmethod
    def _code(cls, value):
        """A blank code is refused in the words every bad body of this route gets."""
        if not value.strip():
            raise ValueError("pending and code are required")
        return value


class ChangeCredentials(Lenient):
    """`POST /api/auth/change-credentials` (blank means missing)."""

    current_password: Optional[StrictStr] = None
    new_username: Optional[StrictStr] = None
    new_password: Optional[StrictStr] = None


class PasswordCheck(Lenient):
    """The password typed again: `POST /api/auth/confirm-password` and `POST /api/auth/totp/setup`."""

    current_password: Optional[StrictStr] = None


class TotpConfirm(Lenient):
    """`POST /api/auth/totp/confirm`."""

    code: Optional[StrictStr] = None


class TotpDisable(Lenient):
    """`POST /api/auth/totp/disable`."""

    current_password: Optional[StrictStr] = None
    code: Optional[StrictStr] = None


class ApiKeyCreate(Lenient):
    """`POST /api/auth/api-keys`."""

    label: StrictStr
    scopes: Optional[List[StrictStr]] = None
    expires_days: Optional[Union[StrictInt, StrictFloat]] = Field(default=None, description="Unit: days from now.")

    @field_validator("label")
    @classmethod
    def _label(cls, value):
        """The label trimmed: not blank, and at most `MAX_API_KEY_LABEL_LENGTH` characters."""
        value = value.strip()
        if not value:
            raise ValueError("'label' is required")
        if len(value) > MAX_API_KEY_LABEL_LENGTH:
            raise ValueError(f"'label' must be at most {MAX_API_KEY_LABEL_LENGTH} characters")
        return value

    @field_validator("scopes")
    @classmethod
    def _scopes(cls, value):
        """The scopes as `adminAuth.check_scopes` accepts and orders them (an empty list or an unknown scope is
        refused); `None`, not sent, stays `None` and the route makes an `admin` key."""
        if value is None:
            return None
        from planetgen.admin import auth as adminAuth
        try:
            return list(adminAuth.check_scopes(value))
        except ValueError as exc:
            raise ValueError(f"'scopes': {exc}")

    @field_validator("expires_days")
    @classmethod
    def _expires(cls, value):
        """`expires_days`, when given, is more than 0 and at most `MAX_API_KEY_LIFETIME_DAYS`."""
        if value is not None and not (0 < value <= MAX_API_KEY_LIFETIME_DAYS):
            raise ValueError(f"'expires_days' must be more than 0 and at most {MAX_API_KEY_LIFETIME_DAYS}")
        return value


class SettingsChanges(Body):
    """`POST /api/admin/settings/plan` and `POST /api/admin/settings`: `changes` maps an option's dotted path to its
    new value, or to `{"reset": true}` to remove it from config.json so the default applies. `expect_hash` is the
    `file_hash` the form was drawn from."""

    changes: Dict[StrictStr, Any]
    expect_hash: Optional[StrictStr] = None


class SettingsUpdate(Body):
    """`POST /api/admin/settings/update/plan` and `POST /api/admin/settings/update` (ADM.140): `remove` lists the stale keys
    (dotted paths) to take out of config.json and `apply` the recommended options to write with their recommended value.
    `expect_hash` is the `file_hash` the page was drawn from."""

    remove: List[StrictStr] = []
    apply: List[StrictStr] = []
    expect_hash: Optional[StrictStr] = None


class BackupRestore(Body):
    """`POST /api/admin/backups/<name>/restore`: the parts to restore (all when `null`) and the settings file's
    `file_hash` the page was drawn from."""

    parts: Optional[List[StrictStr]] = None
    expect_hash: Optional[StrictStr] = None


class UpdateRequest(Body):
    """`POST /api/admin/update`: an empty object; nothing in the request reaches the command that runs."""


class SettingsImport(Body):
    """`POST /api/admin/settings/import`: `document` is an export as `GET /api/admin/settings/export` gives it (the
    file's own layout); with `check_only` it is checked and nothing is saved. `expect_hash` is the `file_hash` the
    page was drawn from."""

    document: Dict[StrictStr, Any]
    expect_hash: Optional[StrictStr] = None
    check_only: StrictBool = False


class NamingKeyChange(Body):
    """`POST /api/admin/naming-key`: a key, or `draw`."""

    key: Optional[StrictStr] = None
    draw: StrictBool = False

    @model_validator(mode="after")
    def _one(self):
        """Exactly one of the two: `draw` true, or a `key`, which is replaced here by its parsed form
        (`naming_key.parse_key`)."""
        from planetgen.names import naming_key

        if self.draw:
            if self.key is not None:
                raise ValueError("send 'key' or 'draw', not both")
            return self
        if self.key is None:
            raise ValueError("send 'key' (8 hex digits) or 'draw': true")
        self.key = naming_key.parse_key(self.key)
        return self


class LockoutLift(Lenient):
    """`POST /api/admin/lockouts/lift`: one lockout, or `all`."""

    scope: Optional[StrictStr] = None
    subject: Optional[StrictStr] = None
    all: Optional[StrictBool] = None

    @model_validator(mode="after")
    def _one(self):
        """Either `all` true, or a `scope` (`ip` or `user`) with a `subject` of at most
        `throttle.MAX_SUBJECT_LENGTH` characters."""
        if self.all is True:
            return self
        if self.scope not in throttle.SCOPES:
            raise ValueError("'scope' must be 'ip' or 'user'")
        if not self.subject or not self.subject.strip() or len(self.subject) > throttle.MAX_SUBJECT_LENGTH:
            raise ValueError("'subject' is required")
        return self


class RunAction(Lenient):
    """`POST /api/admin/work/<id>/control`."""

    action: Optional[StrictStr] = None

    @model_validator(mode="after")
    def _known(self):
        """`action` is one of the three this route knows."""
        if self.action not in ("cancel", "clear", "retry-held"):
            raise ValueError("'action' must be cancel, clear or retry-held")
        return self


class TuningAction(Lenient):
    """`POST /api/admin/work/tuning` (OPS.158): fix (`pin`), release (`unpin`) or forget (`clear`) what the queue has learned for a job kind."""

    action: StrictStr = Field(description="One of `pin`, `unpin` or `clear`.")
    kind: StrictStr = Field(description="The job kind: `unit:<command>`, `cut:<command>`, `api:<ref>` or `fn:<name>`.", max_length=160)
    mb: Optional[StrictFloat] = Field(default=None, description="Unit: count of megabytes, the claim to fix; `pin` only.")

    @model_validator(mode="after")
    def _check(self):
        """A known `action`, a `kind` in one of the four forms and, for `pin`, a claim `mb` from 150 to 1,000,000."""
        if self.action not in ("pin", "unpin", "clear"):
            raise ValueError("'action' is 'pin', 'unpin' or 'clear'")
        if not re.match(r"^(unit|cut|api|fn):[\w.:\-]+$", self.kind):
            raise ValueError("'kind' is unit:<command>, cut:<command>, api:<ref> or fn:<name>")
        if self.action == "pin" and (self.mb is None or not 150 <= self.mb <= 1_000_000):
            raise ValueError("'mb' is a claim between 150 and 1,000,000 megabytes")
        return self


class QueueAction(Lenient):
    """`POST /api/admin/work/queue`."""

    action: Optional[StrictStr] = None

    @model_validator(mode="after")
    def _known(self):
        """`action` is one of the four this route knows."""
        if self.action not in ("pause", "resume", "stop-all", "resume-all"):
            raise ValueError("'action' must be pause, resume, stop-all or resume-all")
        return self


class ImageUpload(Body):
    """`POST /api/admin/images/<kind>` (a PNG, JPEG, ICO or SVG, by `kind`) and `POST /api/auth/avatar` (a PNG, JPEG,
    ICO or GIF): the picture as base64 text."""

    data: StrictStr
