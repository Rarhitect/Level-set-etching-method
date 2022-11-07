from setuptools import setup, Extension

module = Extension(name='huge_lib', sources=['huge_lib.pyx'])

setup(
    name='huge_lib',
    version='1.0',
    author='roman.alyaev',
    ext_modules=[module]
)
