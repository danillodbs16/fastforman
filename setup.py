from setuptools import setup, Extension
from Cython.Build import cythonize

extensions = [
    Extension(f"fastforman.{name}", [f"src/fastforman/{name}.pyx"])
    for name in ("GeometricSimplicialComplex", "VietorisRipsComplex")
]

setup(ext_modules=cythonize(extensions, language_level=3))
