import os
from pathlib import Path

from setuptools import Extension, setup

setup(
    name="svhc",
    version="0.43.dev0",
    description="Statistically Validated Hierarchical Clustering",
    long_description=Path("README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    packages=["svhc"],
    package_data={"svhc": ["example/*.dat"]},
    python_requires=">=3.9",
    install_requires=[
        "numpy>=1.21", "scipy>=1.7", "fastcluster>=1.1.24",
        "pandas>=1.3", "matplotlib>=3.4", "seaborn>=0.11", "meboot>=0.2",
    ],
    ext_modules=[Extension("svhc._kernels", ["svhc/_kernels.pyx"], optional=True,
                           extra_compile_args=["-O3"] if os.name == "posix" else [])],
    scripts=["bin/svhc", "bin/svhc_benchmark", "bin/svhc_plot"],
    author="Christian Bongiorno",
    author_email="pvofeta@gmail.com",
    license="GPL",
)
