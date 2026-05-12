# opticks Models and analysis tools for optical system engineering
#
# Copyright (C) Egemen Imre
#
# Licensed under GNU GPL v3.0. See LICENSE.md for more info.
__version__ = "0.1.0"

import numpy as np
import portion as Portion
from astropy import units as u
from astropy.units import Quantity

# Pure counting cycle unit: 1 cycle = 1 (dimensionless), not 2π rad.
# astropy's u.cy = 2π rad (an angle unit). This unit is used for spatial
# and angular frequency ratios in the MTF chain where "cycles" is a
# dimensionless count, not an angle.
cy_count = u.def_unit(
    ["cycles", "cy_count"],
    doc="Pure counting cycle — an irreducible unit distinct from astropy's "
    "u.cy (= 2π rad). Used for spatial and angular frequency throughout "
    "the MTF chain. Registered into the astropy units namespace, so it is "
    "also accessible as ``u.cycles`` or ``u.cy_count``.",
    namespace=u.__dict__,
)


class UnitInterval(Portion.Interval):
    """Subclass the Interval class to handle units.

    This fixes the problem between the infinity definitions
    of Portion and the unit handler (astropy, pint etc.)."""

    @classmethod
    def from_atomic(cls, left, lower, upper, right):

        # change the inf to np.inf, assign units if possible
        if isinstance(lower, Portion.const._PInf):
            lower = np.inf
            if isinstance(upper, u.Quantity):
                lower = lower * upper.unit  # type: ignore[operator]
        elif isinstance(lower, Portion.const._NInf):
            lower = -1 * np.inf
            if isinstance(upper, u.Quantity):
                lower = lower * upper.unit  # type: ignore[operator]

        if isinstance(upper, Portion.const._PInf):
            upper = np.inf
            if isinstance(lower, u.Quantity):
                upper = upper * lower.unit  # type: ignore[operator]
        elif isinstance(upper, Portion.const._NInf):
            upper = -1 * np.inf
            if isinstance(lower, u.Quantity):
                upper = upper * lower.unit  # type: ignore[operator]

        return super().from_atomic(left, lower, upper, right)


# Create the Portion Interval API with the new shorthand
P = Portion.create_api(UnitInterval)

# shorthand for Quantity
Q_ = Quantity
