from setuptools import setup, Extension

module = Extension(name='one_lib', sources=['one_lib.pyx'])

setup(
    name='one_lib',
    version='2.0',
    author='roman.alyaev',
    ext_modules=[module]
)
