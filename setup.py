from setuptools import setup, find_packages

setup(
    name='gfetchseq',
    version='0.1',
    description='Fetch DNA gh38 sequences into a formatted fasta file from a gatk_interval file',
    url='http://github.com/lexxxxxxa/gfetchseq',
    author='Lexa',
    author_email='37634801+alp78@users.noreply.github.com',
    license='MUNI',
    install_requires=['bioblend', 'json', 'csv', 'time', 'datetime', 'logging',
    'pandas', 'termcolor', 'biopython'],
    packages=find_packages(),
    entry_points=dict(
        console_scripts=['gfetchseq=src.main']
    )
)