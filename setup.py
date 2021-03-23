# -*- coding: utf-8 -*-
"""
Setup for bpmsimulator module.

:Authors:
    Mark Driver <mdd31>
"""

from setuptools import setup
import setuptools

setup(name='bpmsimulator',
      use_scm_version=True,
      setup_requires=['setuptools_scm'],
      description='Module containing parameter informaiton for Bead Per Monomer (BPM) CGMD approaches.',
      url='https://bitbucket.org/mdd31/',
      author='Mark Driver',
      author_email='mdd31',
      license='AGPLv3',
      packages=setuptools.find_packages(),
      package_data={'':['test/resources/*.*','resources/*', 'resources/*/*','resources/*/*/*']},
      install_requires=[],
      zip_safe=False)
