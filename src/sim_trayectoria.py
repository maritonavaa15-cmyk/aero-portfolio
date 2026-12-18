import csv
import math
from dataclasses import dataclass
from pathlib import Path


@dataclass
class RocketParams:
    dry_mass_kg: float = 12.0
    prop_mass_kg: float = 8.0
    thrust_n: float = 1400.0
    burn_time_s: float = 4.5
    cd: float = 0.55
    area_m2: float = 0.018
    g: float = 9.81
    rho0: float = 1.225
    scale_height_m: float = 8500.0


def air_density(h: float, rho0: float, scale_height: float) -> float:
    if h < 0:
        return rho0
    return rho0 * math.exp(-h / scale_height)


def simulate(params: RocketParams, dt: float = 0.01, max_time_s: float = 120.0):
    if dt <= 0:
        raise ValueError("dt debe ser mayor que 0")

    t = 0.0
    h = 0.0
    v = 0.0
    mass = params.dry_mass_kg + params.prop_mass_kg
    mdot = params.prop_mass_kg / params.burn_time_s if params.burn_time_s > 0 else 0.0

    rows = []
    max_h = 0.0
    max_v = 0.0
    burnout_h = 0.0
    burnout_logged = False

    while t <= max_time_s:
        thrust = params.thrust_n if t < params.burn_time_s else 0.0
        if thrust > 0.0 and mass > params.dry_mass_kg:
            mass = max(params.dry_mass_kg, mass - mdot * dt)
        else:
            thrust = 0.0
            if not burnout_logged:
                burnout_h = h
                burnout_logged = True

        rho = air_density(h, params.rho0, params.scale_height_m)
        drag = 0.5 * rho * params.cd * params.area_m2 * v * abs(v)
        accel = (thrust - drag) / mass - params.g

        # Euler semi-implícito: actualiza v y luego usa la nueva v para h
        v += accel * dt
        h += v * dt
        t += dt

        max_h = max(max_h, h)
        max_v = max(max_v, v)
        rows.append((round(t, 4), round(h, 3), round(v, 3), round(accel, 3), round(mass, 3)))

        if t > params.burn_time_s and h <= 0.0:
            h = 0.0
            break

    return {
        "apogee_m": max_h,
        "max_velocity_mps": max_v,
        "burnout_altitude_m": burnout_h,
        "flight_time_s": t,
        "rows": rows,
    }


def save_csv(rows, output_path: Path):
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s", "altitude_m", "velocity_mps", "accel_mps2", "mass_kg"])
        writer.writerows(rows)


if __name__ == "__main__":
    rocket = RocketParams()
    result = simulate(rocket, dt=0.01)
    save_csv(result["rows"], Path("outputs/trayectoria_1d.csv"))
    print(f"Apogeo: {result['apogee_m']:.1f} m")
    print(f"Velocidad max: {result['max_velocity_mps']:.1f} m/s")
    print(f"Altitud en burnout: {result['burnout_altitude_m']:.1f} m")
    print(f"Tiempo total: {result['flight_time_s']:.2f} s")
