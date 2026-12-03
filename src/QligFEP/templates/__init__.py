"""FEP input file template system.

Provides Python-defined templates and configuration dataclasses for generating
MD input files (.inp) with explicit parameter control.

Examples:
    Inspect parameter dictionaries directly::

        >>> from QligFEP.templates import EQ5_2FS_PARAMS
        >>> print(EQ5_2FS_PARAMS)
        {'steps': 50000, 'stepsize': 2.0, 'temperature': 'T_VAR', ...}

    Render a complete input file::

        >>> from QligFEP.templates import get_equilibration_configs, render_md_input
        >>> configs = get_equilibration_configs("2fs", shell_radius=25)
        >>> eq5 = configs[4]
        >>> content = render_md_input(
        ...     params=eq5.params,
        ...     lambda1="0.500",
        ...     lambda2="0.500",
        ...     trajectory_file="eq5.dcd",
        ...     final_file="eq5.re",
        ...     restart_file="eq4.re",
        ... )
        >>> print(content)
        [MD]
        steps                     50000
        stepsize                  2.0
        ...

    Render a production MD file::

        >>> from QligFEP.templates import get_production_config, render_md_input
        >>> config = get_production_config("2fs", shell_radius=25)
        >>> content = render_md_input(
        ...     params=config.params,
        ...     lambda1="0.500",
        ...     lambda2="0.500",
        ...     trajectory_file="md_0500_0500.dcd",
        ...     final_file="md_0500_0500.re",
        ...     restart_file="eq5.re",
        ...     energy_file="md_0500_0500.en",
        ... )
"""

from QligFEP.templates.equilibration import (
    EQ1_PARAMS,
    EQ2_1FS_PARAMS,
    EQ2_2FS_PARAMS,
    EQ3_1FS_PARAMS,
    EQ3_2FS_PARAMS,
    EQ4_1FS_PARAMS,
    EQ4_2FS_PARAMS,
    EQ5_1FS_PARAMS,
    EQ5_2FS_PARAMS,
    RESFEP_EQ1_PARAMS,
    RESFEP_EQ2_PARAMS,
    RESFEP_EQ3_PARAMS,
    RESFEP_EQ4_PARAMS,
    EquilibrationConfig,
    get_equilibration_configs,
    get_resfep_equilibration_configs,
)
from QligFEP.templates.md_template import MDParameters, render_md_input
from QligFEP.templates.neq import (
    NEQ_ENDPOINT_1FS_PARAMS,
    NEQ_ENDPOINT_2FS_PARAMS,
    get_neq_endpoint_config,
)
from QligFEP.templates.production import (
    PRODUCTION_1FS_PARAMS,
    PRODUCTION_2FS_PARAMS,
    ProductionConfig,
    get_production_config,
)
from QligFEP.templates.qfep import (
    calculate_kT,
    complementary_lambda,
    format_energy_files,
    render_qfep_input,
)
from QligFEP.templates.qprep import (
    QprepFEPParameters,
    QprepProteinParameters,
    QprepResFEPParameters,
    render_qprep_fep_input,
    render_qprep_protein_input,
    render_qprep_resfep_input,
)
from QligFEP.templates.run_local import LocalRunConfig, render_local_run
from QligFEP.templates.sections import (
    format_distance_restraints,
    format_sequence_restraint,
    format_wall_restraints,
)

__all__ = [
    # Core
    "MDParameters",
    "render_md_input",
    # Equilibration
    "EquilibrationConfig",
    "get_equilibration_configs",
    "EQ1_PARAMS",
    "EQ2_2FS_PARAMS",
    "EQ3_2FS_PARAMS",
    "EQ4_2FS_PARAMS",
    "EQ5_2FS_PARAMS",
    "EQ2_1FS_PARAMS",
    "EQ3_1FS_PARAMS",
    "EQ4_1FS_PARAMS",
    "EQ5_1FS_PARAMS",
    # Equilibration (QresFEP protocol)
    "get_resfep_equilibration_configs",
    "RESFEP_EQ1_PARAMS",
    "RESFEP_EQ2_PARAMS",
    "RESFEP_EQ3_PARAMS",
    "RESFEP_EQ4_PARAMS",
    # Production
    "ProductionConfig",
    "get_production_config",
    "PRODUCTION_2FS_PARAMS",
    "PRODUCTION_1FS_PARAMS",
    # Non-equilibrium endpoints
    "get_neq_endpoint_config",
    "NEQ_ENDPOINT_2FS_PARAMS",
    "NEQ_ENDPOINT_1FS_PARAMS",
    # Sections
    "format_distance_restraints",
    "format_sequence_restraint",
    "format_wall_restraints",
    # Qfep
    "calculate_kT",
    "complementary_lambda",
    "format_energy_files",
    "render_qfep_input",
    # Qprep
    "QprepFEPParameters",
    "QprepProteinParameters",
    "QprepResFEPParameters",
    "render_qprep_fep_input",
    "render_qprep_protein_input",
    "render_qprep_resfep_input",
    # Local run script
    "LocalRunConfig",
    "render_local_run",
]
