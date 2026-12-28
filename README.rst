gfetchseq
=========

A Python tool that fetches the DNA sequences of repeats from the public Galaxy server, `usegalaxy.org <https://usegalaxy.org>`_, and saves them in a FASTA file. It works as a command or as a Python function.

Input files
-----------

The first argument is an interval file or a BED file, with tab-separated columns.

An interval file (``.interval``) starts with a header line and uses one of these formats:

- ``repName repStart repEnd``
- ``repName repStart repEnd Strand``
- ``repName repStart repEnd repName``
- ``repName repStart repEnd Strand repName``
- ``repName repStart repEnd repName Strand``

A BED file (``.bed``) uses this format only:

- ``repName repStart repEnd repName Score Strand``

Arguments
---------

1. Path of the interval or BED file
2. Genome code, for example ``hg19`` or ``hg38``
3. Your Galaxy API key
4. ``yes`` to convert the sequences to upper case, otherwise ``no``
5. ``yes`` to remove the files from Galaxy after the download, otherwise ``no``

Output files
------------

- A FASTA file with all the sequences, in the folder of the input file
- A BED file converted from the input, when the input is an interval file

The record IDs of the FASTA file have the format ``repName_repStart-repEnd_repNameStrand``.

Requirements
------------

- Python 3.6.7 or later
- bioblend 0.13.0 or later
- biopython 1.74 or later
- pandas 0.25.1 or later
- termcolor 1.1.0 or later

Installation
------------

.. code-block:: bash

   git clone https://github.com/alp78/gfetchseq
   cd gfetchseq

Use as a command
----------------

Copy the executable to a folder of your ``PATH``:

.. code-block:: bash

   sudo cp command/gfetchseq /usr/local/bin/

Then run it from any folder:

.. code-block:: bash

   gfetchseq repeats.bed hg38 YOUR_API_KEY yes no

Use as a function
-----------------

1. Create a folder at the root of your project, with an empty ``__init__.py`` file.
2. Copy ``function/gfetchseq.py`` into this folder.
3. Import the function and call it with the same five arguments:

.. code-block:: python

   from folder.gfetchseq import gfetchseq

   gfetchseq("repeats.bed", "hg38", "YOUR_API_KEY", "yes", "no")
