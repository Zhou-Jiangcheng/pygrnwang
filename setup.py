import os
import platform
import shutil
import subprocess
import sys
import tempfile
from setuptools import setup, Distribution
from setuptools.command.build_py import build_py as _build_py
from setuptools.command.develop import develop as _develop
from distutils.command.build_scripts import build_scripts as _build_scripts

# Try to import editable_wheel (for `pip install -e .`)
try:
    from setuptools.command.editable_wheel import editable_wheel as _editable_wheel
except ImportError:
    # If the setuptools version is too old and does not support PEP 660, set it to None
    _editable_wheel = None

project_root = os.path.dirname(os.path.abspath(__file__))
platform_exec = "exe" if platform.system() == "Windows" else "bin"


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


def _compile_dir(src_dir: str, out_bin: str, extra_flags: list[str]) -> None:
    # Compile the module before its users and keep compiler-specific .mod
    # files out of the source tree. Each backend has its own qpalloc layout.
    sources = sorted(
        (name for name in os.listdir(src_dir) if name.endswith(".f")),
        key=lambda name: (name != "qpalloc.f", name),
    )
    cmd = ["gfortran", *(os.path.join(src_dir, name) for name in sources),
           "-O3", *extra_flags, "-o", out_bin]
    print(subprocess.list2cmdline(cmd))
    with tempfile.TemporaryDirectory() as build_dir:
        proc = subprocess.run(cmd, cwd=build_dir, text=True, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"[pygrnwang] Fortran compile failed for {src_dir}\n"
            f"Error:\n{proc.stderr or proc.stdout}"
        )


def install_binaries(target_exec_dir, copy_to_system=True):
    """
    Core logic: compile Fortran and copy all binaries files into conda's bin directory
    target_exec_dir: directory to store compilation outputs (build directory or source directory)
    copy_to_system: whether to copy the compiled binaries to the environment's bin directory
    """
    print(f"[pygrnwang] Starting custom installation logic...")

    if not shutil.which("gfortran"):
        raise ValueError(r"Please install gfortran.")

    # Check whether Java is available on PATH
    if shutil.which("java") is None:
        print(
            "[pygrnwang] Warning: Java not found on PATH. "
            "obspy will be used to compute arrival times."
        )

    # Ensure the output directory exists
    target_exec_dir = os.path.abspath(target_exec_dir)
    os.makedirs(target_exec_dir, exist_ok=True)

    # Get the bin directory of the current conda environment
    if platform.system() == "Windows":
        env_bin_dir = os.path.join(sys.exec_prefix, "Scripts")
    else:
        env_bin_dir = os.path.join(sys.exec_prefix, "bin")

    print(f"[pygrnwang] Target environment bin: {env_bin_dir}")

    # 1. Compile Fortran
    fortran_src_root = os.path.join(project_root, "fortran_src_codes")
    fortran_subdirs = {
        "edgrn2.0_src": f"edgrn2.{platform_exec}",
        "edcmp2.0_src": f"edcmp2.{platform_exec}",
        "edstat2027_src": f"edstat2027.{platform_exec}",
        "qssp2020_src": f"qssp2020.{platform_exec}",
        "qssp2027_src": f"qssp2027.{platform_exec}",
        "spgrn2012_src": f"spgrn2012.{platform_exec}",
        "spgrn2020_src": f"spgrn2020.{platform_exec}",
        "qseis06_src": f"qseis06.{platform_exec}",
        "qseis2025_src": f"qseis2025.{platform_exec}",
        "qseis2027_src": f"qseis2027.{platform_exec}",
    }

    for src_folder, bin_name in fortran_subdirs.items():
        fortran_src_dir = os.path.join(fortran_src_root, src_folder)
        output_binary = os.path.join(target_exec_dir, bin_name)

        if platform.system() == "Darwin":
            extra = ["-static-libgfortran", "-static-libgcc"]
        else:
            extra = ["-static"]

        env_fflags = os.environ.get("PYGRNWANG_FFLAGS", "")
        if env_fflags:
            extra += env_fflags.split()
        if src_folder in ("qseis2025_src", "qseis2027_src", "qssp2027_src"):
            extra += ["-ffixed-line-length-none"]
        if src_folder in ("qseis2027_src", "qssp2027_src", "edstat2027_src"):
            extra += ["-std=legacy"]

        print(f"[pygrnwang] Compiling {src_folder} -> {output_binary}")
        _compile_dir(fortran_src_dir, output_binary, extra)

        # Copy the executable to conda/bin
        if copy_to_system and os.path.exists(output_binary):
            dest_link = os.path.join(env_bin_dir, bin_name)
            print(f"[pygrnwang] Installing binary to {dest_link}")
            try:
                shutil.copy2(output_binary, dest_link)
                st = os.stat(dest_link)
                os.chmod(dest_link, st.st_mode | 0o111)
            except Exception as e:
                print(f"[Warning] Could not copy binary to {env_bin_dir}: {e}")

    # 2. Keep a package-local JAR for both regular and editable installs.
    source_jar = os.path.join(project_root, "pygrnwang", "exec", "TauP.jar")
    output_binary = os.path.join(target_exec_dir, "TauP.jar")
    if os.path.abspath(source_jar) != os.path.abspath(output_binary):
        shutil.copy2(source_jar, output_binary)
    if copy_to_system and os.path.exists(output_binary):
        dest_link = os.path.join(env_bin_dir, "TauP.jar")
        print(f"[pygrnwang] Installing binary to {dest_link}")
        try:
            shutil.copy2(output_binary, dest_link)
            st = os.stat(dest_link)
            os.chmod(dest_link, st.st_mode | 0o111)
        except Exception as e:
            print(f"[Warning] Could not copy binary to {env_bin_dir}: {e}")


# --- Custom command classes ---


class CustomBuildScripts(_build_scripts):
    """Stage TauP.jar in wheel .data/scripts for installation into Scripts/bin."""

    def copy_scripts(self):
        # A JAR is binary: the default command tries to decode Python shebangs.
        self.mkpath(self.build_dir)
        outfiles = []
        updated_files = []
        for script in self.scripts:
            outfile, copied = self.copy_file(script, self.build_dir)
            outfiles.append(outfile)
            if copied:
                updated_files.append(outfile)
        return outfiles, updated_files


class CustomBuildPy(_build_py):
    """Controls `pip install .`"""

    def run(self):
        _build_py.run(self)
        # Standard install: compile into build/lib/pygrnwang/exec
        exec_dir = os.path.join(self.build_lib, "pygrnwang", "exec")
        install_binaries(exec_dir, copy_to_system=False)
        # Ship the exact compilable 2027 source trees alongside the binaries.
        for name in ("qseis2027_src", "qssp2027_src"):
            source = os.path.join(project_root, "fortran_src_codes", name)
            dest = os.path.join(self.build_lib, "pygrnwang", "fortran_src_codes", name)
            self.mkpath(dest)
            for filename in sorted(os.listdir(source)):
                if filename in ("LICENSE", "Makefile") or filename.endswith((".f", ".h", ".inp")):
                    self.copy_file(os.path.join(source, filename), os.path.join(dest, filename))


class CustomDevelop(_develop):
    """Controls `python setup.py develop`"""

    def run(self):
        _develop.run(self)
        # Development install: compile directly into the source directory pygrnwang/exec
        exec_dir = os.path.join(project_root, "pygrnwang", "exec")
        install_binaries(exec_dir)


# Collect cmdclass
cmd_classes = {
    "build_py": CustomBuildPy,
    "build_scripts": CustomBuildScripts,
    "develop": CustomDevelop,
}

# Extra handling for `pip install -e .` (PEP 660)
if _editable_wheel:

    class CustomEditableWheel(_editable_wheel):
        """Controls `pip install -e .`"""

        def run(self):
            _editable_wheel.run(self)
            # Editable install is also treated as development mode; compile into the source directory
            exec_dir = os.path.join(project_root, "pygrnwang", "exec")
            install_binaries(exec_dir)

    cmd_classes["editable_wheel"] = CustomEditableWheel


setup(cmdclass=cmd_classes, distclass=BinaryDistribution)
