[![DOI](https://zenodo.org/badge/github/1425775842.svg)](https://doi.org/10.5281/zenodo.25131001)  
# Fourier Deband for PixInsight

Removes CMOS row/column banding (and optionally checkerboard and periodic interference
patterns) by estimating them in the 2-D Fourier spectrum and subtracting the estimate from
the original image. Stars, halos and saturated cores are protected so they do not leak into
the estimate; optional adaptive amplitude matching handles bands whose strength varies
across the sensor. Single images or batches of calibrated subs.

* `FourierDeband.js` – the script (version 1.4). Install: PixInsight › Script › Feature Scripts › Add
  (folder containing the file), then Script › Utilities › FourierDeband.
* `FourierDeband_how_it_works.docx` – user guide and technical description: quick start,
  recommended settings, the algorithm step by step with equations, validation, troubleshooting.


The numerical core between `// ==== CORE BEGIN` and `// ==== CORE END` is plain ECMAScript 5
without PixInsight objects; the dialog and file handling are tested against the
PixInsight classes.

![Project Screenshot](./Menu.webp)

Author: Black Rig (Erellaz). License: MIT

# Installing

The URL to use for the PixInsight scripts automatic upload:

https://raw.githubusercontent.com/erellaz/SatelliteTrailRemover/refs/heads/main/updates/  
Note 1: the url for PixInsight updates must have a trailing slash to work (if the url is copied into a forum or a web page, those editors may automatically drop the trailing slash).

Note 2: if you try to access the second url via a browser you get a 404 error, this is an expected behavior, the same as with all other PixInsight scripts installed or updated via url.

Note 3: a script that goes into Model Builder (so the script that integrates into WBPP) cannot be signed: Signing needs a #feature-id line, while the builder explicitly forbids to have one. So all Pipeline builder scripts will show a warning “no valid signature”. The interactive scripts, however, are signed with my developer ID.

1, 2 and 3 are well documented problems all PixInsight developers have to contend with. It is up to the PixInsight Development Team to do something about it. The alternative is to copy the scripts from the GitHub repo directly (first link), but then you lose the automatic updates functionality.
