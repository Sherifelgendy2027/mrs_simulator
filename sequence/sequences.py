"""PRESS and STEAM single-voxel sequences (timing + simple signal-weight model)."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import config


def steady_state_factor(tr: float, t1: float, flip_deg: float) -> float:
    """Spoiled steady-state longitudinal weighting: sin(a)(1-E1)/(1-cos(a)E1)."""
    a = np.deg2rad(flip_deg)
    e1 = np.exp(-tr / t1)
    return float(np.sin(a) * (1 - e1) / (1 - np.cos(a) * e1))


def ernst_angle_deg(tr: float, t1: float) -> float:
    """Ernst angle [deg]: cos(a) = exp(-TR/T1)."""
    return float(np.rad2deg(np.arccos(np.exp(-tr / t1))))


@dataclass
class Sequence:
    """Base class. Times in seconds, flip angles in degrees."""
    tr: float = config.DEFAULT_TR_S
    te: float = config.DEFAULT_TE_S
    tm: float = 0.0
    flips_deg: tuple[float, float, float] = (config.FLIP_EXCITATION_DEG,
                                             config.FLIP_REFOCUS_DEG, config.FLIP_REFOCUS_DEG)
    name: str = field(default="base", init=False)

    def __post_init__(self) -> None:
        if self.te <= 0 or self.tr <= 0:
            raise ValueError("TR and TE must be positive")
        if self.tr <= self.te:
            raise ValueError("TR must exceed TE")

    def pulse_times(self) -> list[float]:
        raise NotImplementedError

    def j_evolution_time(self) -> float:
        """Time over which scalar coupling modulates the echo [s]."""
        return self.te

    def t1_weight(self, t1: float) -> float:
        """Saturation recovery factor from TR and the excitation flip angle."""
        return steady_state_factor(self.tr, t1, self.flips_deg[0])

    def t2_weight(self, t2: float) -> float:
        return float(np.exp(-self.te / t2))

    def coherence_factor(self, t1: float) -> float:
        """Extra amplitude factor (refocusing efficiency, STEAM 1/2 and TM T1 decay)."""
        raise NotImplementedError

    def amplitude_factor(self, t1: float, t2: float) -> float:
        """Total (T1 x T2 x pulse) weighting of a proton group at echo time."""
        return self.t1_weight(t1) * self.t2_weight(t2) * self.coherence_factor(t1)

    def describe(self, print_out: bool = True) -> str:
        """ASCII timing diagram. Printed (and returned) for teaching purposes."""
        text = self._diagram()
        if print_out:
            print(text)
        return text

    def _diagram(self) -> str:
        raise NotImplementedError


@dataclass
class PRESS(Sequence):
    """PRESS: 90 - TE1/2 - 180 - (TE1+TE2)/2 - 180 - TE2/2 - echo (TE = TE1+TE2)."""
    te1_fraction: float = config.PRESS_TE1_FRACTION

    def __post_init__(self) -> None:
        super().__post_init__()
        self.name = "PRESS"

    @property
    def te1(self) -> float:
        return self.te * self.te1_fraction

    @property
    def te2(self) -> float:
        return self.te - self.te1

    def pulse_times(self) -> list[float]:
        return [0.0, self.te1 / 2.0, self.te1 / 2.0 + (self.te1 + self.te2) / 2.0]

    def coherence_factor(self, t1: float) -> float:
        # ideal 180 -> sin^2(b/2)=1 per refocusing pulse; others scale down
        eff = lambda b: np.sin(np.deg2rad(b) / 2.0) ** 2  # noqa: E731
        return float(eff(self.flips_deg[1]) * eff(self.flips_deg[2]))

    def _diagram(self) -> str:
        t = self.pulse_times()
        return (f"PRESS  TR={self.tr*1e3:.0f} ms  TE={self.te*1e3:.1f} ms "
                f"(TE1={self.te1*1e3:.1f}, TE2={self.te2*1e3:.1f})\n"
                f"RF  : |90      |180            |180        echo\n"
                f"time: {t[0]*1e3:5.1f} {t[1]*1e3:8.1f}ms {t[2]*1e3:9.1f}ms {self.te*1e3:9.1f}ms\n"
                f"      0{'-'*8}TE1/2{'-'*6}(TE1+TE2)/2{'-'*6}TE2/2--> ACQ\n"
                f"Gz/Gy/Gx slice-selective on each pulse; spoilers around the 180s")


@dataclass
class STEAM(Sequence):
    """STEAM: 90 - TE/2 - 90 - TM - 90 - TE/2 - echo."""

    def __post_init__(self) -> None:
        if self.tm <= 0:
            self.tm = config.DEFAULT_TM_S
        self.flips_deg = (config.FLIP_EXCITATION_DEG,) * 3 if self.flips_deg == (
            config.FLIP_EXCITATION_DEG, config.FLIP_REFOCUS_DEG, config.FLIP_REFOCUS_DEG) else self.flips_deg
        super().__post_init__()
        self.name = "STEAM"
        if self.tr <= self.te / 2 + self.tm + self.te / 2:
            raise ValueError("TR too short for STEAM timing")

    def pulse_times(self) -> list[float]:
        return [0.0, self.te / 2.0, self.te / 2.0 + self.tm]

    def coherence_factor(self, t1: float) -> float:
        a = [np.sin(np.deg2rad(f)) for f in self.flips_deg]
        # 1/2 from storing one transverse component along z; T1 decay during TM
        return float(0.5 * a[1] * a[2] * np.exp(-self.tm / t1))

    def _diagram(self) -> str:
        t = self.pulse_times()
        return (f"STEAM  TR={self.tr*1e3:.0f} ms  TE={self.te*1e3:.1f} ms  TM={self.tm*1e3:.1f} ms\n"
                f"RF  : |90      |90           |90        echo\n"
                f"time: {t[0]*1e3:5.1f} {t[1]*1e3:8.1f}ms {t[2]*1e3:9.1f}ms\n"
                f"      0{'-'*8}TE/2{'-'*6}TM (z-storage){'-'*6}TE/2--> ACQ\n"
                f"Gz/Gy/Gx slice-selective on each pulse; crusher in TM")


def make_sequence(kind: str, **kwargs) -> Sequence:
    """Factory: ``make_sequence('press', te=0.035)``."""
    kinds = {"press": PRESS, "steam": STEAM}
    if kind.lower() not in kinds:
        raise ValueError(f"unknown sequence {kind!r}")
    return kinds[kind.lower()](**kwargs)
