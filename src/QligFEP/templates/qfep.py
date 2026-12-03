"""qfep.inp template for FEP analysis input files.

Generates qfep input files that specify parameters for free energy
perturbation analysis calculations.
"""


def calculate_kT(temperature: float) -> str:
    """Calculate kT value at given temperature.

    Args:
        temperature: Temperature in Kelvin

    Returns:
        kT value as formatted string with 3 decimal places
    """
    k = 0.0019872041  # kcal/(mol.K)
    return f"{k * temperature:.3f}"


def complementary_lambda(lmbda: str) -> str:
    """Weight of the second state for a first-state weight: the two must sum to one.

    The schedule is not symmetric about 0.5 for every sampling scheme, so the second weight
    cannot be read from the mirrored position of the list.
    """
    return f"{abs(1.0 - float(lmbda)):.3f}"


def format_energy_files(lambdas: list[str]) -> list[str]:
    """Energy file names of the windows, ``md_{lambda1}_{lambda2}.en``, in the order given.

    They are the names of the md inputs: the second weight is the complement of the first.

    Args:
        lambdas: First-state weights as strings (e.g., ["1.000", "0.500", "0.000"])

    Returns:
        List of energy filenames (e.g., ["md_1000_0000.en", "md_0500_0500.en", ...])
    """
    return [
        f"md_{lmbda.replace('.', '')}_{complementary_lambda(lmbda).replace('.', '')}.en" for lmbda in lambdas
    ]


def render_qfep_input(
    total_lambdas: int,
    temperature: float,
    windows: int,
    energy_files: list[str],
) -> str:
    """Render qfep.inp content.

    qfep reads these values positionally, in the order it prompts for them:
    number of energy files, states and off-diagonal elements, kT and points to
    skip, gap bins, minimum points per bin, then one alpha per state above the
    first, off-diagonal count, and the linear combination defining the reaction
    coordinate.

    Alpha is an energy offset added to state 2. It has to be zero: a non-zero
    value shifts the reported dG by exactly that amount, since state 2's weight
    goes from 0 to 1 across the lambda ladder.

    Args:
        total_lambdas: Total number of lambda values
        temperature: Temperature in Kelvin for kT calculation
        windows: Number of windows for FEP analysis
        energy_files: List of energy file names to include

    Returns:
        Complete qfep.inp file content as string
    """
    kT_value = calculate_kT(temperature)

    lines = [
        str(total_lambdas),
        "2  0",
        f"{kT_value}  {windows}",
        str(windows),  # gap bins
        str(windows),  # minimum points per bin
        "0",  # alpha for state 2
        "0",  # off-diagonal elements
        "1 0",  # linear combination of states
    ]

    # Append energy files
    lines.extend(energy_files)

    return "\n".join(lines)
