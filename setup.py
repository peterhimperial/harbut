from __future__ import annotations

import os
from pathlib import Path

import numpy
from setuptools import Extension, find_packages, setup
from setuptools.command.build_ext import build_ext

ROOT = Path(__file__).resolve().parent
README = (ROOT / "README.md").read_text(encoding="utf-8")


def find_eigen() -> str:
    candidates = []
    env = os.environ.get("EIGEN3_INCLUDE_DIR")
    if env:
        candidates.append(Path(env))
    candidates.extend([
        ROOT / "eigen3",
        ROOT / "matlab" / "eigen3",
        Path("/usr/include/eigen3"),
        Path("/usr/local/include/eigen3"),
    ])
    for path in candidates:
        if (path / "Eigen" / "Core").is_file():
            return str(path)
    raise RuntimeError(
        "Eigen 3 was not found. Install Eigen (for example libeigen3-dev on "
        "Ubuntu) or set EIGEN3_INCLUDE_DIR to the directory containing Eigen/."
    )


class HarbutBuildExt(build_ext):
    def build_extensions(self) -> None:
        compiler = self.compiler.compiler_type
        eigen_include = find_eigen()
        for extension in self.extensions:
            extension.include_dirs.append(eigen_include)
            if compiler == "msvc":
                extension.extra_compile_args = ["/std:c++17", "/O2", "/openmp"]
            else:
                extension.extra_compile_args = ["-std=c++17", "-O3", "-fopenmp"]
                extension.extra_link_args = ["-fopenmp"]
        super().build_extensions()


extension = Extension(
    "harbut._beamforming",
    sources=[
        "python/harbut/_beamforming.cpp",
        "src/beamformingCore.cpp",
    ],
    include_dirs=[
        numpy.get_include(),
        "src",
    ],
    language="c++",
)


setup(
    name="harbut",
    version="0.1.0",
    description="HARBUT diffraction tomography and bent-ray time-of-flight tomography",
    license="MIT",
    classifiers=["License :: OSI Approved :: MIT License"],
    long_description=README,
    long_description_content_type="text/markdown",
    python_requires=">=3.10",
    package_dir={"": "python"},
    packages=find_packages("python"),
    install_requires=["numpy>=1.23"],
    extras_require={"test": ["pytest>=7", "scipy>=1.9"]},
    ext_modules=[extension],
    cmdclass={"build_ext": HarbutBuildExt},
    zip_safe=False,
)
