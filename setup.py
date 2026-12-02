import os

import setuptools
import numpy

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name = "scrublet",
    packages = ['scrublet'],
    package_dir={'': 'src'},
    version = '0.2.2',
    description = 'Doublet prediction in single-cell RNA-sequencing data',
    long_description=long_description,
    long_description_content_type="text/markdown",
    author = 'Samuel L. Wolock',
    author_email = 'swolock@gmail.com',
    url = 'https://github.com/swolock/scrublet',
    ext_modules=[] if os.environ.get('SCRUBLET_DISABLE_NATIVE') == '1' else [
        setuptools.Extension(
            'scrublet._native',
            sources=['src/scrublet/_native.c'],
            include_dirs=[numpy.get_include()],
            optional=True,
        ),
    ],
    extras_require={'test': ['pytest']},
    install_requires=['cython', 'numpy>=1.23.5', 'scipy', 'scikit-learn', 'scikit-image', 'matplotlib', 'annoy', 'numba', 'pandas', 'umap-learn'],
    )
