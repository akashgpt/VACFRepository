#!/usr/bin/env python3
"""Build an isolated VACF handoff driver using unchanged upstream entropy code.

Generated core regions are copied verbatim and hashed. No Numerical Recipes
routine or 2PT-MF formula is replaced. Trajectory reconstruction and unrelated
theoretical-memory/conductivity diagnostics are omitted from this frontend.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess


SOURCES = ("zzfunc.f", "dftint.f", "dftcor.f", "realft.f", "four1.f", "polint.f",
	"gamfind.f", "cage.f", "zbrent.f", "gameq.f", "bcalc.f", "bfind2.f",
	"bfind4.f", "bfindm.f", "broydn.f", "funcv.f", "fdjac.f", "fmin.f",
	"lnsrch.f", "qrdcmp.f", "qrupdt.f", "rsolv.f", "rotate.f", "zgasfunc.f", "wofz.f", "hunt.f")


def source_region(source: str, first: str, last: str) -> str:
	"""Extract one uniquely anchored upstream region without rewriting it."""
	if source.count(first) != 1 or source.count(last) != 1:
		raise ValueError("Upstream layout changed: cannot establish a unique core region")
	return source[source.index(first):source.index(last)]


def handoff_header(handoff: Path) -> tuple[int, int, int, float, float, float]:
	"""Validate the header defining compile-time capacities and physical units."""
	with handoff.open() as stream:
		if stream.readline().strip() != "VACF_HANDOFF_V1":
			raise ValueError("Unknown VACF handoff format")
		fields = stream.readline().split()
	if len(fields) != 6:
		raise ValueError("Malformed handoff dimensions")
	species, atoms, lag = map(int, fields[:3])
	spacing, temperature, volume = map(float, fields[3:])
	if species < 1 or atoms < 2 or lag < 8 or not all(math.isfinite(value) and value > 0 for value in (spacing, temperature, volume)):
		raise ValueError("Core requires >=2 atoms, >=8 lag intervals and finite positive spacing/T/V")
	return species, atoms, lag, spacing, temperature, volume


def read_cutoff_trailer(handoff: Path) -> dict[str, float] | None:
	"""Read the per-species VACF cutoffs that the frontend's plateau mode appends to a handoff.

	Args:
		handoff: Frontend ``VACF_HANDOFF_V1`` file.

	Returns:
		Species name mapped to its cutoff in fs, or None for a fixed-cutoff handoff (no trailer).

	Raises:
		ValueError: Malformed trailer.
	"""
	last = handoff.read_text().rstrip("\n").rsplit("\n", 1)[-1]
	if not last.startswith("# CUTOFF_FS "):
		return None
	cutoffs = {}
	for entry in last.split()[2:]:
		name, _, value = entry.partition("=")
		cutoffs[name] = float(value)
		if not math.isfinite(cutoffs[name]) or cutoffs[name] <= 0:
			raise ValueError("Cutoff trailer needs finite positive values")
	return cutoffs


def apply_species_damping(handoff: Path, cutoffs_fs: dict[str, float], core_damping_fs: float) -> str:
	"""Pre-multiply each species' VACF so the core's single Gaussian damping acts as a per-species one.

	The core damps every species with exp(-ln10 (t/D)^2) (0.1 at the damping time D). Multiplying species s by
	exp(-ln10 t^2 (1/c_s^2 - 1/D^2)) first turns the product into exp(-ln10 (t/c_s)^2), i.e. 0.1 at its own
	cutoff c_s <= D. Values below 1e-250 are set to zero so that the core never meets denormals.

	Args:
		handoff: Frontend handoff with a cutoff trailer.
		cutoffs_fs: Cutoff per species name in fs.
		core_damping_fs: Damping time D given to the core, the longest cutoff.

	Returns:
		Text of the handoff with compensated VACF rows (time column, header lines and trailer untouched).

	Raises:
		ValueError: Species mismatch or a cutoff above D.
	"""
	lines = handoff.read_text().rstrip("\n").split("\n")
	species, _atoms, lag = (int(value) for value in lines[1].split()[:3])
	names = [lines[2 + index].split()[0] for index in range(species)]
	if set(names) != set(cutoffs_fs) or max(cutoffs_fs.values()) > core_damping_fs * (1. + 1.e-12):
		raise ValueError("Cutoff trailer does not match the handoff species or exceeds the core damping")
	first = 2 + species
	factor_exponent = [1. / cutoffs_fs[name]**2 - 1. / core_damping_fs**2 for name in names]
	for index in range(first, first + lag + 1):
		tokens = lines[index].split()
		time = float(tokens[0])
		# Damped columns: the total VACF per species, then x, y, z per species (species-major).
		factors = [0. if -math.log(10.) * time**2 * e < -690. else math.exp(-math.log(10.) * time**2 * e) for e in factor_exponent]
		columns = factors + [factors[s] for s in range(species) for _ in range(3)]
		values = [float(token) * factor for token, factor in zip(tokens[1:], columns)]
		lines[index] = tokens[0] + " " + " ".join(f"{(0. if abs(value) < 1.e-250 else value):.17g}" for value in values)
	return "\n".join(lines) + "\n"


def driver_prefix() -> str:
	"""Define the stable trajectory-independent boundary to the existing core."""
	return """\tinclude 'P1'
\tinclude 'const.inc'
\tcharacter*80 handoff_header
\tcharacter*2 atom(ntypmxp)
\tinteger natyp(ntypmxp),atom_count_sum
\treal wmass(ntypmxp),vatyp(ntypmxp),tarr(nstepsp)
\treal vacf(nstepsp,ntypmxp),vacfx(nstepsp,ntypmxp,3)
\treal vacf0(ntypmxp),z(nstepsp,ntypmxp),zx(nstepsp,ntypmxp,3)
\treal dvacf(nstepsp,ntypmxp),rawaxis(3)
\treal delta(ntypmxp),gamma(ntypmxp),Aa(ntypmxp),Ba(ntypmxp),fgas(ntypmxp),Wa(ntypmxp),fghs(ntypmxp)
\treal zgas(nstepsp,ntypmxp),zsol(nstepsp,ntypmxp),fmom(5,ntypmxp),fmom0(5)
\treal diff(ntypmxp),sdiff(ntypmxp),sigx(ntypmxp)
\texternal zzfunc
\tcommon /momcom/ ibtyp,ffind,zfind,z0,g0,d0,f0,fmom0
\tcommon /zcom/ jtyp,kxyz,nintegrate,freq,tarr,vacf,vacfx
\tparameter (evk=11605.,femto=1.e-15,iseed=5)
\tparameter (Wavenumbers=1./femto/cspeed,THz=1./femto*1.e-12)
\tpi=4.*atan(1.)
\tfreqconversion=Wavenumbers
\tif (LTHz) freqconversion=THz
\topen(12,file='vacfout',status='new')
\topen(13,file='vdos.txt',status='new')
\topen(17,file='vgas.txt',status='new')
\topen(122,file='damp.txt',status='new')
\topen(10,file='core_handoff.txt',status='old')
\tread(10,'(a)') handoff_header
\tif (handoff_header.ne.'VACF_HANDOFF_V1') stop 1
\tread(10,*) ntyp,natom,nnint,dt_input,temp,vol
\tif (ntyp.gt.ntypmxp.or.nnint.ge.nstepsp.or.dt_input.ne.potim) stop 2
\tcellmass=0.
\tdo 901 jtyp=1,ntyp
\t read(10,*) atom(jtyp),natyp(jtyp),wmass(jtyp),vacf0(jtyp),rawaxis
\t cellmass=cellmass+natyp(jtyp)*wmass(jtyp)
901\tcontinue
\tatom_count_sum = 0
\tdo 904 jtyp=1,ntyp
\t atom_count_sum = atom_count_sum + natyp(jtyp)
904\tcontinue
\tif (atom_count_sum.ne.natom) stop 3
\tdo 902 i=1,nnint+1
\t read(10,*) tarr(i),(vacf(i,jtyp),jtyp=1,ntyp),((vacfx(i,jtyp,k),k=1,3),jtyp=1,ntyp)
\t if (tarr(i).ne.potim*float(i-1)) stop 4
902\tcontinue
\tclose(10)
\tdensity=cellmass/vol/avn*1.e24
\tdensitynum=natom/vol
\tdo 903 jtyp=1,ntyp
\t vatyp(jtyp)=vol*natyp(jtyp)/natom
903\tcontinue
\tiint=0
\tnintegrate=nnint
\twrite(12,*) 'Frontend: FFT multi-origin atomic VACF; original cosine and entropy core'
\twrite(12,*) 'No electronic/molecular entropy correction or entropy uncertainty supplied'
\twrite(12,*) 'Normalized Cartesian curves; no damping-versus-statistical-error estimate'
\twrite(12,*) 'Average Temperature (K)',temp
\twrite(12,*) 'species/counts/masses',atom(1:ntyp),natyp(1:ntyp),wmass(1:ntyp)
\twrite(12,*) 'volume, spacing, maxlag, damping',vol,potim,nnint,dampfactor
"""


def entropy_input_guard() -> str:
	"""Reject invalid transformed inputs before the unchanged fluid root solves."""
	return """C  Handoff validation: preserve the original first-negative-bin moment behavior.
	do 443 jtyp=1,ntyp
	 if (.not.(z(1,jtyp).gt.0.) .or. .not.(fmom(2,jtyp).gt.0.) .or. .not.(delta(jtyp).gt.0.)) then
	  write(12,*) "Invalid positive VDOS/moment/delta input for type",jtyp
	  stop 6
	 end if
443	continue
"""


def build_adapter(upstream: Path, handoff: Path, build_dir: Path,
		damping_fs: float | None = 500., compiler: str = "gfortran", solid: bool = False) -> dict:
	"""Preserve source regions and compile only available upstream dependencies.

	Args:
		upstream: Read-only author VACFRepository source tree.
		handoff: Validated frontend VACF_HANDOFF_V1 text file.
		build_dir: New isolated build directory; never overwrites source objects.
		damping_fs: Gaussian 0.1-amplitude lag in fs (upstream default 500 fs), or None for the handoff's own
			cutoff (its longest lag). A handoff carrying per-species cutoffs (frontend plateau mode) needs None:
			each species is then damped to 0.1 at its own cutoff and the core runs at the longest one.
		compiler: Installed GNU Fortran-compatible compiler command.
		solid: Use only the upstream ``solid=.TRUE.`` branch for a controlled
			full-tail smoke test; never a fluid 2PT-MF result.

	Returns:
		A dependency/provenance report; missing files are an explicit hard stop.
	"""
	species, atoms, lag, spacing, _, _ = handoff_header(handoff)
	cutoffs = read_cutoff_trailer(handoff)
	if cutoffs is not None and damping_fs is not None:
		raise ValueError("Handoff carries per-species cutoffs: pass damping_fs=None (do not set a second damping)")
	if damping_fs is None:
		damping_fs = lag * spacing  # damping = cutoff
	if not math.isfinite(damping_fs) or damping_fs <= 0:
		raise ValueError("Finite positive damping time required")
	required = ("main.f", "P1", "const.inc", *SOURCES)
	missing = [name for name in required if not (upstream / name).is_file()]
	if missing:
		raise ValueError("Cannot build original entropy core; missing sources: " + ", ".join(missing))
	if shutil.which(compiler) is None:
		raise ValueError(f"Fortran compiler not found: {compiler}")
	source = (upstream / "main.f").read_text()
	cosine = source_region(source, "C  Cosine Transform", "C  Compute parameters appearing in the exponential memory function theory")
	warning = "\t if (dvacf(nintegrate,jtyp) .gt. errav(nintegrate)) print*, 'WARNING: Damping exceeds uncertainty.  Consider changing nintegrate.'\n"
	if cosine.count(warning) != 1:
		raise ValueError("Upstream damping diagnostic changed; inspect before building")
	cosine = cosine.replace(warning, "")
	unstable_uncertainty = """\t sum = 0.
\t sum2 = 0.
\t do 311 k=1,3
\t  sum = sum + zx(1,jtyp,k)/3.
\t  sum2 = sum2 + zx(1,jtyp,k)*zx(1,jtyp,k)/3.
311\t continue
         diff(jtyp) = vacf0(jtyp)*z(1,jtyp)/1.e5/3.
\t sigx(jtyp) = sqrt(sum2 - sum*sum)"""
	stable_uncertainty = """\t sum = 0.
\t do 311 k=1,3
\t  sum = sum + zx(1,jtyp,k)/3.
311\t continue
\t sum2 = 0.
\t do 312 k=1,3
\t  sum2 = sum2 + (zx(1,jtyp,k) - sum)**2/3.
312\t continue
         diff(jtyp) = vacf0(jtyp)*z(1,jtyp)/1.e5/3.
\t sigx(jtyp) = sqrt(sum2)"""
	if cosine.count(unstable_uncertainty) != 1:
		raise ValueError("Upstream directional diffusion diagnostic changed; inspect before building")
	# Algebraically identical population variance avoids cancellation for isotropic axes.
	cosine = cosine.replace(unstable_uncertainty, stable_uncertainty)
	cosine += "\t write(12,'(a5,e12.5,a3,e12.5)') atom(jtyp),diff(jtyp),'+-',sdiff(jtyp)\n31\tcontinue\n"
	moments = source_region(source, "C  Calculcate Entropy.", "C  Compute theoretical VACF of the form sech(at)cos(bt)")
	unchanged_moments_delta_sha256 = hashlib.sha256(moments.encode()).hexdigest()
	# The open species loop's delta expression is preserved; close it without
	# unrelated sech/oscillator diagnostic models that require trajectory derivatives.
	moments += "44\tcontinue\n"
	first_tail = "\tif (solid) then"
	if source.count(first_tail) != 1:
		raise ValueError("Upstream entropy tail changed")
	tail = source[source.index(first_tail):]
	build_dir.mkdir(parents=True, exist_ok=False)
	for name in SOURCES:
		shutil.copy2(upstream / name, build_dir / name)
	shutil.copy2(upstream / "const.inc", build_dir / "const.inc")
	if cutoffs is None:
		shutil.copy2(handoff, build_dir / "core_handoff.txt")
	else:
		(build_dir / "core_handoff.txt").write_text(apply_species_damping(handoff, cutoffs, damping_fs))
	capacity = 1 << (lag.bit_length() + 2)
	parameters = (upstream / "P1").read_text()
	for name, value in (("ntypmxp", species), ("nstepsp", capacity), ("potim", spacing), ("dampfactor", damping_fs)):
		parameters, count = re.subn(r"\b" + name + r"\s*=\s*[-+0-9.eE]+", f"{name} = {value:.17g}", parameters)
		if count != 1:
			raise ValueError(f"Cannot unambiguously set upstream parameter {name}")
	if solid:
		parameters, count = re.subn(r"\bsolid\s*=\s*\.(?:TRUE|FALSE)\.", "solid = .TRUE.", parameters)
		if count != 1:
			raise ValueError("Cannot unambiguously set upstream solid branch")
	(build_dir / "P1").write_text(parameters)
	prefix = driver_prefix()
	if cutoffs is not None:  # record the per-species cutoff=damping (fs) in the core's own log, vacfout
		prefix += "".join(f"\twrite(12,*) 'VACF cutoff=damping (fs) {name} {value:.10g}'\n" for name, value in cutoffs.items())
	(build_dir / "main_handoff.f").write_text(prefix + cosine + moments + entropy_input_guard() + tail)
	# Match the upstream GNU makefile precision and optimization choices.  Its
	# macOS-only link SDK flag is deliberately not carried into this Linux build.
	flags = ["-ffixed-line-length-136", "-fdefault-real-8", "-Wall", "-fno-automatic", "-O4"]
	command = [compiler, *flags, "-o", "main_handoff", "main_handoff.f", *SOURCES]
	report = {"upstream": str(upstream.resolve()), "upstream_main_sha256": hashlib.sha256(source.encode()).hexdigest(),
		"copied_sources": {name: hashlib.sha256((upstream / name).read_bytes()).hexdigest() for name in required},
		"unchanged_moments_delta_sha256": unchanged_moments_delta_sha256,
		"unchanged_entropy_tail_sha256": hashlib.sha256(tail.encode()).hexdigest(),
		"changes": ["Metadata/VACF input instead of XDATCAR velocity reconstruction",
			"No trajectory derivative, sech/exponential-memory, conductivity or damping/error diagnostics",
			"Directional diffusion uncertainty uses an algebraically stable three-axis population variance",
			"Original cosine integration and 2PT-MF expressions preserved; no replacement numerical routines",
			"Reject nonpositive/invalid zero-frequency VDOS, second moment, or delta before legacy gas root solving",
			"GNU flags match upstream makefile except its macOS-only SDK link flag; do not reuse bundled objects"],
		"compile_command": command, "species": species, "atoms": atoms, "lags": lag,
		"core_capacity": capacity, "solid_branch_smoke_only": solid,
		"damping_fs": damping_fs, "cutoff_fs_per_species": cutoffs,
		"molecular_entropy_validated": False}
	completed = subprocess.run(command, cwd=build_dir, text=True, capture_output=True)
	report["compile_returncode"] = completed.returncode
	(build_dir / "compile.log").write_text(completed.stdout + completed.stderr)
	(build_dir / "dependency_report.json").write_text(json.dumps(report, indent=2) + "\n")
	if completed.returncode:
		raise ValueError(f"Original core compile failed; see {build_dir / 'compile.log'}")
	return report


def main() -> None:
	"""Build the isolated original entropy core or explain a clean explicit stop."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--upstream", type=Path, required=True)
	parser.add_argument("--handoff", type=Path, required=True)
	parser.add_argument("--build-dir", type=Path, required=True)
	parser.add_argument("--damping-fs", help="Gaussian damping time (0.1 at this lag) in fs, or 'cutoff' for the handoff's own "
		"longest lag; default 500, or the per-species cutoffs when the handoff carries them (frontend plateau mode)")
	parser.add_argument("--compiler", default="gfortran")
	parser.add_argument("--solid", action="store_true", help="controlled upstream solid-branch smoke only")
	arguments = parser.parse_args()
	try:
		damping = arguments.damping_fs
		if damping is None:
			damping = None if read_cutoff_trailer(arguments.handoff) is not None else 500.
		elif damping == "cutoff":
			damping = None
		else:
			damping = float(damping)
		report = build_adapter(arguments.upstream, arguments.handoff, arguments.build_dir,
			damping, arguments.compiler, arguments.solid)
	except (ValueError, OSError) as error:
		parser.exit(2, f"Stopped: {error}\nNo replacement entropy method was used.\n")
	print(json.dumps(report, indent=2))


if __name__ == "__main__":
	main()
