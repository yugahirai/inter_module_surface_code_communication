"""The circuits of the modular hyperbolic surface codes."""

from ._bell_seams import BellBuilder
from ._hyperbolic_builder import DEFAULT_SCHEDULE, HyperbolicBuilder
from ._nontraversable import NonTraversableBuilder
from ._surfaces import get_surface
from ._walking import WalkingBuilder


def builder_classes(surface):
    if surface.traversable:
        return (HyperbolicBuilder, WalkingBuilder, BellBuilder)
    return (NonTraversableBuilder,)


def schedules(surface: str) -> list[str]:
    classes = builder_classes(get_surface(surface))
    return [name for cls in classes for name in cls.SCHEDULES]


def make_builder(
    surface: str,
    L: int,
    rounds: int = None,
    schedule: str = DEFAULT_SCHEDULE,
    gap: int = None,
    placement: str = "ul",
    flow_start: int = None,
    manual_detectors=(),
):
    # L: data qubits along a side of a module; builder.build() is the circuit
    if schedule not in schedules(surface):
        raise ValueError(
            f"the schedule for {surface} must be one of {schedules(surface)}, "
            f"got {schedule!r}"
        )
    surface = get_surface(surface)
    cls = next(c for c in builder_classes(surface) if schedule in c.SCHEDULES)
    return cls(
        surface,
        L,
        2 * L + 1 if rounds is None else rounds,
        schedule,
        surface.gap if gap is None else gap,
        placement,
        surface.flow_start if flow_start is None else flow_start,
        manual_detectors,
    )
