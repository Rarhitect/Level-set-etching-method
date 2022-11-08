from setuptools import setup, Extension
import numpy

module = Extension(name='one_lib', sources=['one_lib.pyx'], include_dirs=[numpy.get_include()])

setup(
    name='one_lib',
    version='3.11',
    author='roman.alyaev',
    ext_modules=[module]
)
