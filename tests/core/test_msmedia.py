# -*- coding: utf-8 -*-
from types import SimpleNamespace

import pytest

from modelseedpy.core.msmedia import MediaCompound, MSMedia


@pytest.fixture
def media():
    """Glucose at uptake 10, oxygen at uptake 20, acetate excretion only."""
    m = MSMedia("glc_media", name="Glucose minimal")
    m.add_compound("cpd00027", -10, 1000, concentration=5.0, name="D-Glucose")
    m.add_compound("cpd00007", -20, 1000, name="O2")
    m.add_compound("cpd00029", 0, 1000, name="Acetate")
    return m


def bounds(m):
    return {c.id: (c.lower_bound, c.upper_bound) for c in m.mediacompounds}


def test_from_dict_reads_all_three_formats():
    m = MSMedia.from_dict(
        {
            "cpd00027": 10,
            "cpd00007": (-20, 500),
            "cpd00029": {
                "id": "cpd00029",
                "lower_bound": -1,
                "upper_bound": 2,
                "concentration": 0.5,
                "name": "Acetate",
            },
        }
    )
    assert bounds(m) == {
        "cpd00027": (-10, 1000),
        "cpd00007": (-20, 500),
        "cpd00029": (-1, 2),
    }
    acetate = m.find_mediacpd("cpd00029")
    assert acetate.concentration == 0.5
    assert acetate.name == "Acetate"


def test_to_dict_minimal_round_trips_the_uptake(media):
    """
    The minimal format is an uptake rate, -lower_bound, on the way in and on
    the way out, so a round trip keeps every compound's uptake. Writing
    upper_bound here turned a 10 uptake into 1000.
    """
    assert media.to_dict() == {"cpd00027": 10, "cpd00007": 20, "cpd00029": 0}
    again = MSMedia.from_dict(media.to_dict())
    assert {c.id: c.lower_bound for c in again.mediacompounds} == {
        "cpd00027": -10,
        "cpd00007": -20,
        "cpd00029": 0,
    }


def test_to_dict_bounds_and_complete_round_trip(media):
    assert bounds(MSMedia.from_dict(media.to_dict("bounds"))) == bounds(media)
    complete = media.to_dict("complete")
    assert complete["cpd00027"] == {
        "id": "cpd00027",
        "lower_bound": -10,
        "upper_bound": 1000,
        "concentration": 5.0,
        "name": "D-Glucose",
    }
    again = MSMedia.from_dict(complete)
    assert bounds(again) == bounds(media)
    assert again.find_mediacpd("cpd00007").name == "O2"


def test_to_dict_rejects_an_unknown_format(media):
    with pytest.raises(ValueError, match="Invalid output_type"):
        media.to_dict("verbose")


def test_find_add_and_remove_compounds(media):
    assert media.find_mediacpd("cpd00027").name == "D-Glucose"
    assert media.find_mediacpd("cpd99999") is None

    added = media.add_compound("cpd00009", -100, 100, name="Phosphate")
    assert isinstance(added, MediaCompound)
    assert media.find_mediacpd("cpd00009") is added

    removed = media.remove_compounds(["cpd00007", "cpd99999"])
    assert [c.id for c in removed] == ["cpd00007"]
    assert [c.id for c in media.mediacompounds] == ["cpd00027", "cpd00029", "cpd00009"]
    # the DictList index is rebuilt, so lookups by id still work
    assert media.mediacompounds.get_by_id("cpd00009") is added


def test_copy_is_independent_and_keeps_every_field(media):
    media.media_ref = "123/4/5"
    dup = media.copy()
    assert dup is not media
    assert (dup.id, dup.name, dup.media_ref) == (
        "glc_media",
        "Glucose minimal",
        "123/4/5",
    )
    assert media.to_dict("complete") == dup.to_dict("complete")
    dup.find_mediacpd("cpd00027").lower_bound = -1
    dup.remove_compounds(["cpd00029"])
    assert media.find_mediacpd("cpd00027").lower_bound == -10
    assert media.find_mediacpd("cpd00029") is not None


def kbase_media(info=None):
    cpds = [
        SimpleNamespace(id="cpd00027", maxFlux=10, minFlux=-100, concentration=5.0),
        SimpleNamespace(id="cpd00029", maxFlux=0, minFlux=-1000, concentration=None),
    ]
    return SimpleNamespace(
        id="kb_media", name="KBase glucose", info=info, mediacompounds=cpds
    )


def test_from_kbase_object_turns_uptake_limits_into_exchange_bounds():
    """KBase maxFlux is the uptake limit, so the exchange bounds are negated."""
    m = MSMedia.from_kbase_object(kbase_media())
    assert (m.id, m.name, m.media_ref) == ("kb_media", "KBase glucose", None)
    assert bounds(m) == {"cpd00027": (-10, 100), "cpd00029": (0, 1000)}
    assert m.find_mediacpd("cpd00027").concentration == 5.0
    assert m.find_mediacpd("cpd00027").maxFlux == 10


def test_from_kbase_object_takes_id_and_reference_from_workspace_info():
    info = SimpleNamespace(id="Carbon-D-Glucose", reference="12/3/1")
    m = MSMedia.from_kbase_object(kbase_media(info))
    assert (m.id, m.name, m.media_ref) == (
        "Carbon-D-Glucose",
        "Carbon-D-Glucose",
        "12/3/1",
    )
