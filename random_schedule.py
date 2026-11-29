"""A predetermined random stepsize schedule. Outputs are exact rational numbers."""
from fractions import Fraction
import random

GAIN = Fraction(146, 25)
FIRST_LOW = Fraction(1, 4)
FIRST_HIGH = Fraction(3, 5)
LAST = Fraction(5, 12)
BRIDGE_SUM = GAIN - 4

def level_steps(level, rng=None):
    """Yield 4**level - 1 dimensionless steps h. The physical step is h/L."""
    if not isinstance(level, int) or level < 0:
        raise ValueError("level must be a nonnegative integer")
    if rng is None:
        rng = random.Random()
    if level == 0:
        return
    scale = GAIN ** (level - 1)
    first = FIRST_HIGH if rng.getrandbits(1) else FIRST_LOW
    for bridge in (first, BRIDGE_SUM - first - LAST, LAST):
        yield from level_steps(level - 1, rng)
        yield 1 + scale * bridge
    yield from level_steps(level - 1, rng)

def convex_steps(horizon, smoothness=1, rng=None):
    """Schedule for a known horizon. All padding steps are 1/L."""
    if not isinstance(horizon, int) or horizon < 0 or smoothness <= 0:
        raise ValueError("require a nonnegative integer horizon and positive smoothness")
    M = Fraction(smoothness)
    level = 0
    while 4 ** (level + 1) <= horizon + 1:
        level += 1
    for step in level_steps(level, rng):
        yield step / M
    for _ in range(horizon - (4**level - 1)):
        yield 1 / M

def strong_level(strong_convexity, smoothness):
    if not 0 < strong_convexity <= smoothness:
        raise ValueError("require 0 < strong convexity <= smoothness")
    ratio = Fraction(smoothness) / Fraction(strong_convexity)
    level, mass = 0, Fraction(1)
    while mass < 1 + 2 * ratio:
        level += 1
        mass *= GAIN
    return level

def strong_steps(strong_convexity, smoothness, rng=None):
    """Infinite sequence. Each complete block halves both certified expected errors."""
    level = strong_level(strong_convexity, smoothness)
    if rng is None:
        rng = random.Random()
    M = Fraction(smoothness)
    while True:
        for step in level_steps(level, rng):
            yield step / M
