
from typing import Sequence, MutableSequence, Tuple, List

from Bio.SeqFeature import SeqFeature, FeatureLocation


def dedupl_features(
    new_features: MutableSequence[SeqFeature],
    extant_features: Sequence[SeqFeature]) -> MutableSequence[SeqFeature]:
    # Function absolutely deduplicates feature list.
    # "Absolutely" means that only features starting at the same position
    #   and ending at the same posotion will be removed.
    # Requires that coverage thresholds to be sorted in ascending order.
    # :param new_features: list of recently discovered features;
    # :param extant_features: list of features that existed before `new_features`
    #   was discovered;

    # Create the tuple of coordinates in order not to extract these locations each time
    extant_coords: MutableSequence[Tuple[int, int]] = tuple(
        (
            (f.location.start, f.location.end) for f in extant_features
        )
    )

    # Deduplication goes below
    i: int
    start_end: Tuple[int, int]
    for i in range(len(new_features)-1, -1, -1):
        # Tuple of structure (<START_POS>, <END_POS>)
        start_end = (new_features[i].location.start, new_features[i].location.end)
        # If feature at this location exists -- remove it from `extant_features`
        if start_end in extant_coords:
            del new_features[i]

    return new_features


def merge_overlapping_features(
    features: MutableSequence[SeqFeature]) -> MutableSequence[SeqFeature]:
    # Function merges overlapping features with the same label.
    # Overlap means next.start < current.end (0-based, end-exclusive).
    # Touching features (next.start == current.end) are not merged.
    # :param features: list of features sorted by (start, end);

    if len(features) == 0:
        return []

    merged_features: List[SeqFeature] = []

    current: SeqFeature = features[0]

    i: int
    for i in range(1, len(features)):
        next_feature: SeqFeature = features[i]
        same_label: bool = current.qualifiers.get('label') == next_feature.qualifiers.get('label')
        overlaps: bool = next_feature.location.start < current.location.end

        if same_label and overlaps:
            merged_end: int = max(int(current.location.end), int(next_feature.location.end))
            current = SeqFeature(
                FeatureLocation(start=int(current.location.start), end=merged_end),
                type=current.type,
                qualifiers=dict(current.qualifiers)
            )
        else:
            merged_features.append(current)
            current = next_feature

    merged_features.append(current)

    return merged_features
