"""Build data/nuclides.csv and data/gammas.csv from two public sources.

    python3 tools/update_nuclides.py                    download both
    python3 tools/update_nuclides.py iaea.csv endf.tgz  use downloaded copies

The IAEA LiveChart table gives half-lives, masses and decay modes of ground
states. The ENDF/B decay library adds excited (metastable) states, how often
each decay ends in one, the average energy of the radiation, and the
energies of the gamma and X-rays.
"""
import csv
import io
import math
import re
import sys
import tarfile
import urllib.request
from pathlib import Path

IAEA_URL = ("https://nds.iaea.org/relnsd/v1/data"
            "?fields=ground_states&nuclides=all")
ENDF_URL = ("https://www.nndc.bnl.gov/endf-releases/releases/B-VIII.1/decay/"
            "decay-version.VIII.1.tar.gz")
OUTPUT = Path(__file__).resolve().parent.parent / "data" / "nuclides.csv"
GAMMA_OUTPUT = OUTPUT.with_name("gammas.csv")
NEUTRON_MASS = 1.00866491595    # u

# What each decay does to (Z, A).
SHIFTS = {
    "A": (-2, -4), "B-": (1, 0), "2B-": (2, 0),
    "EC": (-1, 0), "B+": (-1, 0), "EC+B+": (-1, 0),
    "2EC": (-2, 0), "2B+": (-2, 0),
    "P": (-1, -1), "2P": (-2, -2), "N": (0, -1), "2N": (0, -2),
}
EMITTED = {"N": (0, -1), "P": (-1, -1), "A": (-2, -4)}
# "B-2N" is a beta decay followed by two neutrons, and so on.
DELAYED = re.compile(r"^(B-|B\+|EC)(\d?)(N|P|A|SF)$")


def is_delayed(mode):
    return DELAYED.match(mode) is not None


def daughter(mode, z, a):
    """(Z, A) after an IAEA decay mode, or None for fission."""
    if mode in SHIFTS:
        dz, da = SHIFTS[mode]
        return z + dz, a + da
    match = DELAYED.match(mode)
    if not match or match[3] == "SF":
        return None
    dz = 1 if match[1] == "B-" else -1
    count = int(match[2] or 1)
    pz, pa = EMITTED[match[3]]
    return z + dz + count * pz, a + count * pa


def iaea_branches(row):
    """List of (mode, daughter, fraction) that adds up to 1."""
    known, unknown = {}, []
    for i in (1, 2, 3):
        mode = row[f"decay_{i}"].strip()
        percent = row[f"decay_{i}_%"].strip()
        if mode == "SF+EC+B+":
            mode = "SF"
        # Cluster decays (14C, 24Ne...) are left out: about 1e-9 or less.
        if mode not in SHIFTS and mode != "SF" and not is_delayed(mode):
            continue
        if percent:
            known[mode] = float(percent)
        else:
            unknown.append(mode)

    # A main mode without a percentage gets whatever is left over.
    # A delayed mode without one is too uncertain to use.
    main_total = sum(p for m, p in known.items() if not is_delayed(m))
    main_unknown = [m for m in unknown if not is_delayed(m)]
    if main_unknown and main_total < 100:
        known[main_unknown[0]] = 100 - main_total

    # The table counts delayed decays inside the main beta mode,
    # so take them out of it to avoid counting them twice.
    for mode in [m for m in known if is_delayed(m)]:
        family = ("B-",) if mode.startswith("B-") else ("EC+B+", "B+", "EC")
        for main in family:
            if main in known:
                known[main] = max(0.0, known[main] - known[mode])
                break

    z = int(row["z"])
    a = z + int(row["n"])
    total = sum(known.values())
    return [(m, daughter(m, z, a), p / total)
            for m, p in known.items() if p > 0]


# ENDF writes a decay as digits: 1.5 is a beta decay, then a neutron.
ENDF_STEPS = {"1": ("B-", 1, 0), "2": ("EC+B+", -1, 0), "3": ("IT", 0, 0),
              "4": ("A", -2, -4), "5": ("N", 0, -1), "6": ("SF", 0, 0),
              "7": ("P", -1, -1)}


def endf_number(text):
    """ENDF drops the E from exponents: 1.5-3 means 1.5e-3."""
    return float(re.sub(r"(?<=[\d.])([+-])", r"e\1", text.strip()) or 0)


def endf_branches(z, a, modes):
    """List of (mode, daughter, fraction). Daughters are (Z, A, state)."""
    result = []
    for code, state, fraction in modes:
        digits = f"{code:g}".replace(".", "")
        name = ""
        dz = da = 0
        for digit in sorted(set(digits), key=digits.index):
            step, pz, pa = ENDF_STEPS[digit]
            count = digits.count(digit)
            # IAEA style: "B-2N", and "ECP" instead of "EC+B+P".
            if name == "EC+B+":
                name = "EC"
            name += (str(count) if count > 1 else "") + step
            dz += count * pz
            da += count * pa
        target = None if "6" in digits else (z + dz, a + da, state)
        if fraction > 0:
            result.append((name, target, fraction))
    total = sum(f for _, _, f in result)
    return [(m, t, f / total) for m, t, f in result]


def gamma_lines(rows, first, spectra):
    """[(keV, photons per decay)] from the spectra that start at a row."""
    lines = []
    at = first
    for _ in range(spectra):
        kind, form = endf_number(rows[at][1]), int(rows[at][2])
        count = int(rows[at][5])
        scale = endf_number(rows[at + 1][0])
        at += 2
        if form != 1:
            for _ in range(count):
                size = math.ceil(int(rows[at][4]) / 6)
                # 0 is gamma rays; 9 is X-rays and annihilation radiation.
                if kind in (0, 9):
                    lines.append((endf_number(rows[at][0]) / 1000,
                                  scale * endf_number(rows[at + 1][2])))
                at += 1 + size
        if form != 0:   # a continuous spectrum, maybe with uncertainties
            uncertain = int(rows[at][3])
            at += (1 + math.ceil(int(rows[at][4]) / 3)
                   + math.ceil(int(rows[at][5]) / 3))
            if uncertain:
                at += 1 + math.ceil(int(rows[at][4]) / 6)

    # Leave out what no detector would notice, but keep something for nuclides
    # that only have weak lines.
    lines = [x for x in lines if x[0] >= 15 and x[1] >= 1e-5]
    strongest = sorted((x[1] for x in lines), reverse=True)[:5]
    limit = min(1e-3, strongest[-1]) if strongest else 0
    return sorted(x for x in lines if x[1] >= limit)


def read_endf(data):
    """{(Z, A, state): {...}} from the decay section (MF=8, MT=457)."""
    nuclides = {}
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for member in archive:
            if not member.name.endswith(".endf"):
                continue
            text = archive.extractfile(member).read().decode("ascii", "replace")
            rows = [[line[i:i + 11] for i in range(0, 66, 11)]
                    for line in text.splitlines() if line[70:75] == " 8457"]
            z, a = divmod(round(endf_number(rows[0][0])), 1000)
            state, stable = int(rows[0][3]), int(rows[0][4]) == 1
            if z == 0:
                continue    # the free neutron
            # Average energy per decay in eV, each followed by its uncertainty:
            # electrons, then gamma and X-rays, then alphas and the like.
            beta, _, gamma, _, alpha, _ = map(endf_number, rows[2])
            # Followed by the list of decay modes.
            first = 2 + math.ceil(int(rows[1][4]) / 6)
            modes = []
            for row in rows[first + 1:first + 1 + int(rows[first][5])]:
                code, final, _, _, fraction, _ = map(endf_number, row)
                modes.append((code, int(final), fraction))
            nuclides[z, a, state] = {
                "symbol": member.name.split("_")[1],
                "half_life": endf_number(rows[1][0]),
                "stable": stable,
                "gammas": [] if stable else gamma_lines(
                    rows, first + 1 + math.ceil(int(rows[first][4]) / 6),
                    int(rows[0][5])),
                "mass": endf_number(rows[0][1]) * NEUTRON_MASS,
                "branches": [] if stable else endf_branches(z, a, modes),
                # All zero means not known.
                "energies": ((alpha, beta, gamma)
                             if not stable and alpha + beta + gamma > 0
                             else None),
            }
    return nuclides


def read_iaea(text):
    nuclides = {}
    for row in csv.DictReader(text.splitlines()):
        z = int(row["z"])
        if z == 0:
            continue
        stable = row["half_life"].strip() == "STABLE"
        mass = row["atomic_mass"].strip()
        nuclides[z, z + int(row["n"]), 0] = {
            "symbol": row["symbol"].strip(),
            "half_life": float(row["half_life_sec"].strip() or 0),
            "stable": stable,
            "limit": row["operator_hl"].strip(),
            "mass": float(mass) / 1e6 if mass else 0.0,
            "branches": [] if stable else iaea_branches(row),
        }
    return nuclides


def states_swapped(key, iaea, endf):
    """True if the sources disagree on which state is the ground state."""
    value = iaea[key]["half_life"]
    if value <= 0 or key not in endf or endf[key]["half_life"] <= 0:
        return False

    def distance(state):
        other = endf.get((key[0], key[1], state))
        if other is None or other["half_life"] <= 0:
            return math.inf
        return abs(math.log(other["half_life"] / value))

    return distance(0) > math.log(1.5) and distance(1) < math.log(1.1)


def split_by_state(branches, endf_entry):
    """Share each IAEA branch out over the states of its daughter."""
    shares = {}
    for _, target, fraction in endf_entry["branches"] if endf_entry else []:
        if target:
            states = shares.setdefault(target[:2], {})
            states[target[2]] = states.get(target[2], 0) + fraction

    result = []
    for mode, target, fraction in branches:
        if target is None:
            result.append((mode, None, fraction))
            continue
        states = shares.get(target, {0: 1.0})
        total = sum(states.values())
        for state, share in sorted(states.items()):
            result.append((mode, (*target, state), fraction * share / total))
    return result


def merge(iaea, endf):
    merged = {}
    for key, entry in endf.items():
        # Exotic or excited: only ENDF has these.
        if key not in iaea:
            # An excited state weighs practically the same as the ground state.
            ground = iaea.get((key[0], key[1], 0), entry)
            merged[key] = {**entry, "limit": "",
                           "mass": ground["mass"] or entry["mass"]}
    for key, entry in iaea.items():
        other = endf.get(key)
        if states_swapped(key, iaea, endf):
            print(f"{entry['symbol']}-{key[1]}: the sources disagree on the "
                  "ground state, using ENDF")
            merged[key] = {**other, "mass": entry["mass"] or other["mass"],
                           "limit": ""}
            continue
        entry = {**entry, "energies": other["energies"]
                 if other and not entry["stable"] else None}
        if entry["branches"]:
            entry["branches"] = split_by_state(entry["branches"], other)
        elif other and not entry["stable"]:
            entry["branches"] = other["branches"]
        if not entry["stable"] and entry["half_life"] <= 0 and other:
            entry["half_life"] = other["half_life"]
        if not entry["mass"] and other:
            entry["mass"] = other["mass"]
        merged[key] = entry
    return merged


def target_text(target):
    if target is None:
        return ""
    return ":".join(str(part) for part in (target if target[2]
                                           else target[:2]))


def download(url):
    with urllib.request.urlopen(url) as response:
        return response.read()


def main():
    if len(sys.argv) == 3:
        iaea_data, endf_data = (Path(p).read_bytes() for p in sys.argv[1:])
    elif len(sys.argv) == 1:
        iaea_data, endf_data = download(IAEA_URL), download(ENDF_URL)
    else:
        sys.exit(__doc__)

    endf = read_endf(endf_data)
    nuclides = merge(read_iaea(iaea_data.decode("utf-8-sig")), endf)

    OUTPUT.parent.mkdir(exist_ok=True)
    with open(OUTPUT, "w", encoding="utf-8", newline="\n") as file:
        file.write(
            "# Ground states: IAEA Nuclear Data Section, LiveChart of "
            "Nuclides, based on ENSDF.\n"
            "# Excited states, how often they are reached, and energies: "
            "ENDF/B-VIII.1 decay data, NNDC.\n"
            "# Generated by tools/update_nuclides.py.\n"
            "# state: 0 is the ground state, 1 and up are metastable.\n"
            "# half_life_s: seconds, 'stable', or empty if not measured. "
            "limit: GT/LT/GE/AP if not an exact value.\n"
            "# alpha, beta, gamma: average energy per decay in eV, empty if not "
            "known. Neutrinos and fission fragments are left out.\n"
            "# decays: mode>Z:A=fraction or mode>Z:A:state=fraction; "
            "nothing after > if the products are not tracked.\n")
        file.write("Z,A,state,symbol,half_life_s,limit,atomic_mass_u,"
                   "alpha_eV,beta_eV,gamma_eV,decays\n")
        for (z, a, state), entry in sorted(nuclides.items()):
            half_life = entry["half_life"]
            text = ("stable" if entry["stable"]
                    else f"{half_life:.10g}" if half_life > 0 else "")
            mass = f"{entry['mass']:.9f}" if entry["mass"] else ""
            energies = ",".join(f"{e:.7g}" for e in entry["energies"]
                                ) if entry["energies"] else ",,"
            decays = ";".join(f"{m}>{target_text(t)}={f:.10g}"
                              for m, t, f in entry["branches"])
            file.write(f"{z},{a},{state},{entry['symbol']},{text},"
                       f"{entry['limit']},{mass},{energies},{decays}\n")

    with open(GAMMA_OUTPUT, "w", encoding="utf-8", newline="\n") as file:
        file.write(
            "# Gamma rays, X-rays and annihilation radiation above 15 keV: "
            "ENDF/B-VIII.1 decay data, NNDC.\n"
            "# Generated by tools/update_nuclides.py. Weak lines are left "
            "out.\n"
            "# lines: energy in keV:photons per decay\n"
            "Z,A,state,lines\n")
        for (z, a, state), entry in sorted(endf.items()):
            if entry["gammas"]:
                lines = ";".join(f"{energy:.6g}:{count:.4g}"
                                 for energy, count in entry["gammas"])
                file.write(f"{z},{a},{state},{lines}\n")
    print(f"Wrote {GAMMA_OUTPUT}")

    excited = sum(1 for key in nuclides if key[2] > 0)
    print(f"Wrote {len(nuclides) - excited} nuclides and {excited} "
          f"excited states to {OUTPUT}")


if __name__ == "__main__":
    main()
