"""Extract every labelled backbone point and calculate interval stiffness.

This script does not fit a reduced number of line segments and does not omit
any roof-drift level.  For every storey and loading direction it:

1. Reads the completed load-reversal CSV.
2. Keeps one envelope row at every roof-drift level.
3. Sorts the envelope points outward by absolute interstorey displacement.
4. Calculates the slope between every adjacent pair of points.

The force and displacement signs in the labelled CSV are preserved.
"""

from pathlib import Path

import pandas as pd


# Folder locations are found automatically from this Python file.
SCRIPT_DIR = Path(__file__).resolve().parent.parent
INPUT_DIR_CANDIDATES = [
    # When the script is inside intermidiate_fidelity_ID2433_lumped_plasticity/rom_simulink.
    SCRIPT_DIR.parent / "backbone_extraction_labeled" / "backbone_data",
    # When the script is beside simulink_ID2433.slx.
    SCRIPT_DIR.parent
    / "intermidiate_fidelity_ID2433_lumped_plasticity"
    / "backbone_extraction_labeled"
    / "backbone_data",
]
INPUT_DIR = next(
    (folder for folder in INPUT_DIR_CANDIDATES if folder.is_dir()),
    INPUT_DIR_CANDIDATES[0],
)
# Save the backbone and interval stiffness tables in the project input folder.
OUTPUT_DIR = SCRIPT_DIR / "model_and_hysteresis_simulink" / "input_data"

DISPLACEMENT_COLUMN = "interstory_disp_rel_gravity_mm"
FORCE_COLUMN = "story_restoring_force"


def read_storey_reversal_data(storey: int) -> pd.DataFrame:
    """Read and validate the completed reversal data for one storey."""

    csv_path = INPUT_DIR / f"story_{storey}_load_reversal_points.csv"
    if not csv_path.exists():
        raise FileNotFoundError(f"Cannot find labelled reversal file: {csv_path}")

    data = pd.read_csv(csv_path)
    required_columns = [
        "target_abs_drift",
        "direction",
        "cycle",
        "story",
        DISPLACEMENT_COLUMN,
        FORCE_COLUMN,
    ]
    missing_columns = [name for name in required_columns if name not in data.columns]
    if missing_columns:
        raise ValueError(f"{csv_path.name} is missing columns: {missing_columns}")

    # Invalid values cause an error.  They are not silently removed.
    numeric_columns = [
        "target_abs_drift",
        "cycle",
        "story",
        DISPLACEMENT_COLUMN,
        FORCE_COLUMN,
    ]
    for column in numeric_columns:
        data[column] = pd.to_numeric(data[column], errors="raise")

    data["direction"] = data["direction"].astype(str).str.strip().str.lower()
    invalid_directions = set(data["direction"]) - {"positive", "negative"}
    if invalid_directions:
        raise ValueError(
            f"{csv_path.name} contains invalid directions: {invalid_directions}"
        )

    if data[required_columns].isna().any().any():
        raise ValueError(f"{csv_path.name} contains missing values in required columns")

    return data


def select_envelope_points(data: pd.DataFrame) -> pd.DataFrame:
    """Keep exactly one reversal point at every roof drift and direction.

    Positive envelope: row with the maximum restoring force.
    Negative envelope: row with the minimum restoring force.

    The displacement and cycle are taken from that same selected row.
    """

    selected_rows = []

    groups = data.groupby(["target_abs_drift", "direction"], sort=False)
    for (roof_drift, direction), group in groups:
        if direction == "positive":
            selected_index = group[FORCE_COLUMN].idxmax()
        else:
            selected_index = group[FORCE_COLUMN].idxmin()

        selected = group.loc[selected_index].to_dict()
        selected["number_of_candidates"] = len(group)
        selected_rows.append(selected)

    envelope = pd.DataFrame(selected_rows)

    # Confirm that no unique roof-drift/direction group was lost.
    if len(envelope) != groups.ngroups:
        raise RuntimeError("A roof-drift envelope point was omitted")

    envelope["roof_drift_percent"] = 100.0 * envelope["target_abs_drift"]
    envelope["abs_interstory_displacement_mm"] = envelope[
        DISPLACEMENT_COLUMN
    ].abs()
    envelope["abs_restoring_force_kN"] = envelope[FORCE_COLUMN].abs()

    direction_order = {"positive": 0, "negative": 1}
    envelope["direction_order"] = envelope["direction"].map(direction_order)
    envelope = envelope.sort_values(
        ["story", "direction_order", "abs_interstory_displacement_mm"]
    ).reset_index(drop=True)
    envelope["point_number"] = (
        envelope.groupby(["story", "direction"]).cumcount() + 1
    )

    return envelope


def calculate_interval_stiffness(envelope: pd.DataFrame) -> pd.DataFrame:
    """Calculate dF/dd from the origin and between every envelope point."""

    interval_rows = []

    for (storey, direction), branch in envelope.groupby(
        ["story", "direction"], sort=False
    ):
        branch = branch.sort_values("abs_interstory_displacement_mm")

        previous_roof_drift_percent = 0.0
        previous_displacement = 0.0
        previous_force = 0.0

        for interval_number, (_, point) in enumerate(branch.iterrows(), start=1):
            current_displacement = float(point[DISPLACEMENT_COLUMN])
            current_force = float(point[FORCE_COLUMN])
            displacement_change = current_displacement - previous_displacement
            force_change = current_force - previous_force

            if abs(displacement_change) < 1.0e-12:
                raise ZeroDivisionError(
                    f"Storey {storey} {direction}: two interval points have "
                    "the same displacement"
                )

            interval_rows.append(
                {
                    "story": int(storey),
                    "direction": direction,
                    "interval_number": interval_number,
                    "from_roof_drift_percent": previous_roof_drift_percent,
                    "to_roof_drift_percent": float(point["roof_drift_percent"]),
                    "from_displacement_mm": previous_displacement,
                    "to_displacement_mm": current_displacement,
                    "from_force_kN": previous_force,
                    "to_force_kN": current_force,
                    "delta_displacement_mm": displacement_change,
                    "delta_force_kN": force_change,
                    "stiffness_kN_per_mm": force_change / displacement_change,
                }
            )

            previous_roof_drift_percent = float(point["roof_drift_percent"])
            previous_displacement = current_displacement
            previous_force = current_force

    return pd.DataFrame(interval_rows)


def format_csv_number(value: float) -> str:
    """Keep at most six decimals and remove unnecessary trailing zeros."""

    return f"{value:.6f}".rstrip("0").rstrip(".")


def save_results(envelope: pd.DataFrame, intervals: pd.DataFrame) -> None:
    """Save the selected points and all interval stiffnesses as CSV files."""

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    envelope_columns = [
        "story",
        "direction",
        "point_number",
        "roof_drift_percent",
        "target_abs_drift",
        DISPLACEMENT_COLUMN,
        FORCE_COLUMN,
        "abs_interstory_displacement_mm",
        "abs_restoring_force_kN",
        "cycle",
        "number_of_candidates",
    ]
    envelope[envelope_columns].to_csv(
        OUTPUT_DIR / "envelope_points_all_roof_drifts.csv",
        index=False,
        float_format=format_csv_number,
    )
    intervals.to_csv(
        OUTPUT_DIR / "stiffness_at_every_interval.csv",
        index=False,
        float_format=format_csv_number,
    )


def print_results(intervals: pd.DataFrame) -> None:
    """Print a compact, readable stiffness table for every branch."""

    display_columns = [
        "interval_number",
        "from_roof_drift_percent",
        "to_roof_drift_percent",
        "from_displacement_mm",
        "to_displacement_mm",
        "from_force_kN",
        "to_force_kN",
        "stiffness_kN_per_mm",
    ]

    for storey in range(1, 6):
        for direction in ("positive", "negative"):
            branch = intervals[
                (intervals["story"] == storey)
                & (intervals["direction"] == direction)
            ]
            print(f"\nSTOREY {storey} - {direction.upper()}")
            print(branch[display_columns].round(6).to_string(index=False))


def main() -> None:
    all_envelope_points = []

    for storey in range(1, 6):
        reversal_data = read_storey_reversal_data(storey)
        all_envelope_points.append(select_envelope_points(reversal_data))

    envelope = pd.concat(all_envelope_points, ignore_index=True)
    intervals = calculate_interval_stiffness(envelope)

    save_results(envelope, intervals)
    print_results(intervals)

    print(f"\nSaved results in: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
