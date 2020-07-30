# -*- coding: utf-8 -*-
"""
Setup for biomoleculemaker module.

:Authors:
    Mark Driver <mdd31>
"""

from setuptools import setup
import setuptools

setup(name='biomoleculemaker',
      use_scm_version=True,
      setup_requires=['setuptools_scm'],
      description='python scripts for generating CML from SMILES strings and some other file formats ready for calculations using nwchemcmlutils.',
      url='https://bitbucket.org/mdd31/',
      author='Mark Driver',
      author_email='mdd31',
      license='AGPLv3',
      packages=setuptools.find_packages(),
      package_data={'':['test/resources/*.*']},
      install_requires=[],
      zip_safe=False)
