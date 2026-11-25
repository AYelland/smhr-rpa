
#!/usr/bin/env python
# -*- coding: utf-8 -*-

""" A photosphere class. """

from __future__ import division, absolute_import, print_function

__author__ = "Andy Casey <arc@ast.cam.ac.uk>"

import logging
from textwrap import dedent

import astropy.io
import astropy.table

# Create logger.
logger = logging.getLogger(__name__)

class Photosphere(astropy.table.Table):
    """
    A model photosphere object.
    """
    pass


# MOOG writer and identifier.
def _moog_writer(photosphere, filename, **kwargs):
    """
    Writes an :class:`photospheres.photosphere` to file in a MOOG-friendly
    format.

    :param photosphere:
        The photosphere.

    :path filename:
        The filename to write the photosphere to.
    """

    def _get_xi():
        xi = photosphere.meta["stellar_parameters"].get("microturbulence", 0.0)
        if 0 >= xi:
            logger.warning(f"Invalid microturbulence value: {xi:.3f} km/s")
        return xi

    if photosphere.meta["kind"] == "marcs":

        xi = _get_xi()

        output = dedent(f"""
            WEBMARCS
             MARCS (2011) TEFF/LOGG/[M/H]/XI {photosphere.meta['stellar_parameters']['effective_temperature']:.0f}/{photosphere.meta['stellar_parameters']['surface_gravity']:.3f}/{photosphere.meta['stellar_parameters']['metallicity']:.3f}/{xi:.3f}
            NTAU       {len(photosphere):.0f}
            5000.0
            """).lstrip()

        for i, line in enumerate(photosphere):
            output += (
                f" {i + 1:>3.0f} {i + 1:>3.0f} {line['lgTau5']:10.3e} "
                f"{i + 1:>3.0f} {line['T']:10.3e} {line['Pe']:10.3e} "
                f"{line['Pg']:10.3e}\n"
            )

        output += f"        {xi:.3f}\n"
        output += f"NATOMS        0     {photosphere.meta['stellar_parameters']['metallicity']:.3f}\n"
        output += "NMOL          0\n"


    elif photosphere.meta["kind"] == "castelli/kurucz":

        xi = _get_xi()
        
        output = dedent(f"""
            KURUCZ
             CASTELLI/KURUCZ (2004) {photosphere.meta['stellar_parameters']['effective_temperature']:.0f}/{photosphere.meta['stellar_parameters']['surface_gravity']:.3f}/{photosphere.meta['stellar_parameters']['metallicity']:.3f}/{photosphere.meta['stellar_parameters']['alpha_enhancement']:.3f}/{xi:.3f}
            NTAU       {len(photosphere):.0f}
            """).lstrip()

        for line in photosphere:
            output += f" {line['RHOX']:.8e} {line['T']:10.3e}{line['P']:10.3e}{line['XNE']:10.3e}{line['ABROSS']:10.3e}\n"
            
        output += f"        {xi:.3f}\n"
        output += f"NATOMS        0     {photosphere.meta['stellar_parameters']['metallicity']:.3f}\n"
        output += "NMOL          0\n"
        # MOOG11 fails to read if you don't add an extra line
        output += "\n"

    else:
        raise ValueError(f"photosphere kind '{photosphere.meta['kind']}' cannot be written to a MOOG-compatible format")

    with open(filename, "w") as fp:
        fp.write(output)

    return None


def _moog_identifier(*args, **kwargs):
    return isinstance(args[0], basestring) and args[0].lower().endswith(".moog")

# Register the MOOG writer and identifier
astropy.io.registry.register_writer("moog", Photosphere, _moog_writer)
astropy.io.registry.register_identifier("moog", Photosphere, _moog_identifier)
