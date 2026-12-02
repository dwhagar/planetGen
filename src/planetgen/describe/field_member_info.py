# planetgen/describe/field_member_info.py

"""
The bodies an interstellar asteroid field keeps one by one, and the page of one of them (GEN.1105 part 2)
=========================================================================================================

`members_of(conn, field_id)` reads the `field_members` rows of a stored field and answers the list its page shows (heaviest first, each under `<field ID>.<rank hex>`, with its mass, diameter, density,
makeup and status word); `member_info(conn, field_id, rank)` answers one of them with its share of the field's mass, the field it belongs to (its name, where it came from and its history) and the
designations of the heavier and the lighter neighbour. A field has no star, so a body has no orbit of its own here: where it is at any age follows from the field's seed (`field_dispersal.member_position_m`).
`GET /api/objects/<ref>/field-members` and `GET /api/objects/<ref>/field-members/<rank>` serve them and the pages show them. Nothing here is stored.
"""

from planetgen.describe.belt_member_info import neighbour_designations
from planetgen.galaxy import object_uid
from planetgen.physics import belt_page as page_data


class FieldMemberNotFound(ValueError):
    """No field has that id, or the field keeps no body of that rank."""


def _field_row(conn, field_id):
    """The stored row of the field `field_id` (its Object ID, name, mass, origin and history). Raises `FieldMemberNotFound` for no such field and for one stored with no Object ID."""
    row = conn.execute("SELECT id, uid, name, mass_kg, origin, history FROM asteroid_fields WHERE id = ?", (field_id,)).fetchone()
    if row is None or row["uid"] is None:
        raise FieldMemberNotFound(f"no field has the id {field_id}")
    return row


def _entry(object_id, row):
    """One body as the page lists it: the same quantities as a belt body, less the orbit a free body has none of."""
    q = page_data._q
    return {
        "rank": row["member_rank"],
        "designation": object_uid.field_designation(object_id, row["member_rank"]),
        "mass": q(row["mass_kg"], "kg"),
        "diameter": q(2.0 * row["radius_km"], "km"),
        "density": q(row["density_g_cm3"] * 1000.0, "kg_m3"),
        "composition": {"rock": q(row["rock_fraction"], "frac"), "metal": q(row["metal_fraction"], "frac"),
                        "water": q(row["water_fraction"], "frac"), "ice": q(row["ice_fraction"], "frac")},
        "status": {"word": row["status"]},
        "strength": {"roundness_ratio": row["roundness_ratio"], "yield_strength_pa": row["yield_strength_pa"], "binding_energy_j": row["binding_energy_j"]},
    }


def _field_block(field, object_id, **more):
    """The field as a page block: its `designation` and `name`, then `more`."""
    return {"designation": object_uid.format_id(object_id), "name": field["name"], **more}


def _rows(conn, field_id):
    """The `field_members` rows of the field `field_id` in the order of their rank (1 is the heaviest)."""
    return conn.execute("SELECT member_rank, mass_kg, radius_km, density_g_cm3, rock_fraction, metal_fraction, water_fraction, ice_fraction, status,"
                        " roundness_ratio, yield_strength_pa, binding_energy_j FROM field_members WHERE field_id = ? ORDER BY member_rank", (field_id,)).fetchall()


def members_of(conn, field_id):
    """
    The bodies the stored field `field_id` keeps: `field` (its designation, name and mass), `count` and `bodies`, heaviest first (empty for a field with no ledger).

    Raises:
        FieldMemberNotFound: No field has that id.
    """
    field = _field_row(conn, field_id)
    object_id = object_uid.from_bytes(field["uid"])
    rows = _rows(conn, field_id)
    return {
        "field": _field_block(field, object_id, mass=page_data._q(field["mass_kg"], "kg") if field["mass_kg"] else None),
        "count": len(rows),
        "bodies": [_entry(object_id, row) for row in rows],
    }


def member_info(conn, field_id, rank):
    """
    The page data of the body of `rank` (1 is the heaviest) of the stored field `field_id`: `designation`, `rank`, `member` (the entry the field's list holds), `share` of the field's mass, `field` and the
    `previous` and `next` designations (`None` at the ends).

    Raises:
        FieldMemberNotFound: No field has that id, or it keeps no stored body of that rank.
    """
    field = _field_row(conn, field_id)
    object_id = object_uid.from_bytes(field["uid"])
    rows = _rows(conn, field_id)
    ranks = [row["member_rank"] for row in rows]
    if rank not in ranks:
        raise FieldMemberNotFound(f"the field keeps {len(rows)} bodies one by one and none of rank {rank}")
    place = ranks.index(rank)
    previous, following = neighbour_designations(ranks, place, lambda r: object_uid.field_designation(object_id, r))
    shown = _entry(object_id, rows[place])
    mass = field["mass_kg"]
    return {
        "designation": shown["designation"],
        "rank": rank,
        "member": shown,
        "share": rows[place]["mass_kg"] / float(mass) if mass else None,
        "field": _field_block(field, object_id, origin=field["origin"], history=field["history"] or None, individual_count=len(rows)),
        "previous": previous,
        "next": following,
    }
