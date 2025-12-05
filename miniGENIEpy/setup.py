from setuptools import setup, find_packages
from setuptools.command.install import install
from setuptools.command.develop import develop
from setuptools.command.egg_info import egg_info
import subprocess
import os 
import atexit


class CustomInstallCommand(install):
    def run(self):
        install.run(self)

        
class CustomDevelopCommand(develop):
    def run(self):
        develop.run(self)


class CustomEggInfoCommand(egg_info):
    def run(self):
        egg_info.run(self)

    
    

setup(
    name="miniGENIE",  # The name of your package
    version="0.1",  # Package version
    author="Your Name",  # Replace with your name
    author_email="your.email@example.com",  # Replace with your email
    description="A pipeline for generating nucleotide sequences for minigenes.",  # Short description
    long_description=open("README.md").read(),  # Read long description from README.md
    long_description_content_type="text/markdown",  # Ensure the README is rendered correctly on PyPI
    url="https://github.com/your-repo/miniGENIE",  # Replace with your repository URL
    packages=find_packages(),  # Automatically discover all packages
    install_requires=[
        "pandas>=1.0",  # Pandas for data manipulation
        "biopython>=1.77",  # Biopython for sequence processing
        "pysam>=0.22.1",
        "openpyxl",
    ],
    entry_points={
        "console_scripts": [
            "miniGENIE = miniGENIE.main:main",  # Command-line script entry point
        ],
    },
    package_data={
        "miniGENIE": ["data/*"]  # Include data files, e.g., barcodes.txt, motifs.csv
    },
    include_package_data=True,  # Include non-Python files specified in package_data
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",  # Replace with your license
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.10",  # Minimum Python version required
    cmdclass={'install': CustomInstallCommand,
              'develop': CustomDevelopCommand,
              'egg_info': CustomEggInfoCommand,},
)
