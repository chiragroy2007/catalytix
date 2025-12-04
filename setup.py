from setuptools import setup, find_packages

setup(
    name="catalytix",
    version="0.1.0",
    description="A tool to fit Michaelis–Menten enzyme kinetics data.",
    author="Your Name",
    author_email="your.email@example.com",
    packages=find_packages(),
    py_modules=["enzyme_kinetics_fitter"],
    install_requires=[
        "numpy",
        "pandas",
        "matplotlib",
        "scipy",
        "streamlit",
    ],
    entry_points={
        "console_scripts": [
            "enzyme-fitter=enzyme_kinetics_fitter:main",
        ],
    },
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.7",
)
