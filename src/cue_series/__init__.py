"""Exact q-series, integer partitions and modular forms in plain Python."""

from .cyclotomic import CyclotomicNumber, CyclotomicSeries, sqrt_rational, twist, zeta
from .eta import (
    EtaIdentityResult,
    EtaQuotient,
    prove_eta_identity,
    prove_U_identity,
    u_operator_order_bound,
)
from .gamma0 import (
    gamma0_cusp_map,
    gamma0_cusp_width,
    gamma0_cusps,
    gamma0_index,
    level_one_cusp_expansions,
)
from .gamma1 import (
    gamma1_cusp_map,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_generators,
    gamma1_index,
)
from .gammaH import (
    gammaH_cusp_width,
    gammaH_cusps,
    gammaH_genus,
    gammaH_group,
    gammaH_index,
    gammaH_subgroups,
)
from .generalized_eta import (
    Gamma1IdentityResult,
    GeneralizedEtaQuotient,
    prove_gamma1_identity,
)
from .localization import GenusZeroLocalization, Localization, u_polynomial
from .partitions import (
    conjugate,
    crank,
    partition_count,
    partition_series,
    partitions,
    rank,
)
from .products import (
    eta_quotient,
    etamake,
    etaq,
    jacprod,
    prodmake,
    psi,
    qbinomial,
    qpochhammer_series,
    theta3,
    theta4,
)
from .samba import PrecisionError, SambaBasis, modular_polynomial, samba
from .series import QSeries
from .symbolic import q, qpochhammer, series

__version__ = "0.1.0"

__all__ = [
    "q",
    "series",
    "qpochhammer",
    "EtaQuotient",
    "prove_eta_identity",
    "prove_U_identity",
    "u_polynomial",
    "GenusZeroLocalization",
    "Localization",
    "u_operator_order_bound",
    "EtaIdentityResult",
    "gamma0_cusps",
    "gamma0_cusp_width",
    "gamma0_cusp_map",
    "gamma0_index",
    "level_one_cusp_expansions",
    "GeneralizedEtaQuotient",
    "prove_gamma1_identity",
    "Gamma1IdentityResult",
    "gamma1_cusps",
    "gamma1_cusp_width",
    "gamma1_cusp_map",
    "gamma1_index",
    "gamma1_generators",
    "gammaH_group",
    "gammaH_subgroups",
    "gammaH_index",
    "gammaH_cusps",
    "gammaH_cusp_width",
    "gammaH_genus",
    "modular_polynomial",
    "samba",
    "SambaBasis",
    "PrecisionError",
    "QSeries",
    "CyclotomicNumber",
    "CyclotomicSeries",
    "zeta",
    "sqrt_rational",
    "twist",
    "qpochhammer_series",
    "etaq",
    "eta_quotient",
    "jacprod",
    "theta3",
    "theta4",
    "psi",
    "qbinomial",
    "prodmake",
    "etamake",
    "partition_count",
    "partition_series",
    "partitions",
    "conjugate",
    "rank",
    "crank",
]
