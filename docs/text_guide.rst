.. _text-guide:

==========
3D Text
==========

:mod:`yapcad.text3d` turns strings into solids for labelling parts. It can
make raised text, text cut into a face, text sized to fit a width, text
placed on an arbitrary face, and text as a signed distance field.

The DSL exposes ``text_solid``, ``engrave_text``, ``text_solid_fitted`` and
``text_on_surface`` as builtins (see :doc:`dsl_reference`, *Text
Functions*). With ``--representation sdf``, the DSL's ``text_solid``
builds a field. This page covers the Python API.

Fonts
=====

Every function takes a ``font`` argument:

``None`` (default)
    Arial if freetype-py is installed and Arial is found, otherwise the
    block font.
``"block"``
    The built-in block font. It needs nothing installed and has no
    curves. Its character set, ``get_supported_characters()``, is the
    capitals ``A-Z``, the digits ``0-9``, space and ``( ) - . / : _``.
    Lowercase is drawn as capitals, and any other character is drawn as a
    small placeholder block.
a font name, e.g. ``"Helvetica"``
    Searched as ``<name>.ttf`` or ``.otf`` (and lower- and upper-case
    variants of the name) in the
    system font directories: ``/System/Library/Fonts``, ``/Library/Fonts``
    and ``~/Library/Fonts`` on macOS, ``/usr/share/fonts`` and
    ``/usr/local/share/fonts`` on Linux, and the Windows font directory.
a path to a ``.ttf`` / ``.otf`` file
    Used directly.

TrueType rendering needs ``pip install freetype-py``. Without it, every
``font`` choice falls back to the block font. TrueType glyphs keep their
counters, the holes in A, B, D, O, P, Q and R.

Raised text
===========

.. code-block:: python

    from yapcad.text3d import text_solid, text_width
    from yapcad.geom import point
    from yapcad.geom3d import solidbbox

    label = text_solid("AB", height=10.0, depth=2.0)
    solidbbox(label)   # x from 0, baseline at y = 0, z from 0 to 2

    centred = text_solid("AB", height=10.0, depth=2.0, center=point(0, 0, 0))
    block = text_solid("AB", height=10.0, depth=2.0, font="block")

    text_width("ABC", height=5.0)   # the width in mm, for layout

``text_solid(text, height=5.0, depth=1.0, spacing=1.0, center=None,
font=None)`` lays the text out in the XY plane, starting at the origin
with the baseline on y = 0, and extrudes it from z = 0 to ``depth``.
``height`` is the character height in millimetres. ``spacing`` is extra
space between characters. For the block font it is a fraction of the
character width, and for TrueType it is millimetres. ``center`` moves the
centre of the text's bounding box to that point.

Fitting text to a space
=======================

.. code-block:: python

    from yapcad.text3d import (validate_text_fit, text_solid_fitted,
                               calculate_text_height_for_width)

    fits, width, message = validate_text_fit("DARK MATTER LAB",
                                             height=15, max_width=160)
    # False, 208.8, 'Text TOO WIDE: 208.8mm > 160.0mm (overflow: 48.8mm)'

    label, height = text_solid_fitted("DARK MATTER LAB", max_width=160,
                                      depth=2)
    # height is about 10.97 mm, the largest that fits

    calculate_text_height_for_width("ROBOT V1", target_width=100)

``text_solid_fitted(text, max_width, depth, spacing=1.0, font=None,
min_height=3.0)`` returns ``(solid, height)``. It never goes below
``min_height``, so a long string can still overflow. Check with
``validate_text_fit`` if that matters. The measurements above are with
Arial, and other fonts give other numbers.

Text on a face
==============

``text_on_surface(text, surface_center, surface_normal, up_direction,
max_width, depth=1.5, margin=0.0, font=None)`` builds fitted text and
turns it to face ``surface_normal``, with its top toward ``up_direction``:

.. code-block:: python

    from yapcad.text3d import text_on_surface

    # On the -Y face of a part, reading upright
    label = text_on_surface("FRONT", (0, -10, 5), (0, -1, 0), (0, 0, 1),
                            max_width=30, depth=1.5)

The text is centred on ``surface_center`` across the face, and stands on
it: its back face lies on the surface and it protrudes ``depth`` along
the normal. ``margin`` is the gap between the back of the text and the
surface; a negative margin sinks the text into the part, and
``margin=-depth / 2`` centres it on the surface, as releases before 1.3
did by default. ``up_direction`` must not be parallel to the normal.

Engraving
=========

``engrave_text(target, text, position, normal, height=3.0, depth=0.5,
spacing=1.0, font=None)`` cuts text into a face. ``position`` is the point
on the face where the text starts, at the bottom-left of the first
character. ``normal`` is the face's outward normal, and the text is
turned to face it:

.. code-block:: python

    from yapcad.text3d import engrave_text
    from yapcad.geom import point, vect
    from yapcad.geom3d_util import prism

    plate = prism(60, 20, 10)                  # top face at z = 5
    engraved = engrave_text(plate, "HI", point(-10, -3, 5),
                            vect(0, 0, 1, 0), height=6, depth=1)

The cutter reaches ``depth`` below the face and a little above it, for a
clean cut. The result depends on the target:

* A **mesh or BREP** target is cut with ``solid_boolean``, so the engine
  is chosen as for any other boolean (see :doc:`yapBREP`).
* A **field-authored** target, including one whose mesh is deferred, is
  cut with the text's field. The result stays a field and is meshed once:

  .. code-block:: python

      from yapcad import sdf

      plate = sdf.to_solid(sdf.rounded_box((50.0, 30.0, 5.0), 1.0),
                           cell_mm=0.5, defer=True)
      engraved = engrave_text(plate, "V1", point(-10, -4, 2.5),
                              vect(0, 0, 1, 0), height=8.0, depth=0.8)

``engrave_text`` raises ``ValueError`` for a target that is not a solid
or a zero normal. It raises ``RuntimeError`` if the boolean fails, rather
than returning the part uncut. Empty text returns a copy of the target.

Text as a field
===============

``text_field(text, height=3.0, depth=1.0, spacing=1.0, font=None)``
returns an SDF node: the glyphs in the XY plane, extruded from z = 0 to
``depth``, or ``None`` when the text has no glyphs. Use it to emboss,
engrave or blend text into a field-authored part with the operations in
:doc:`sdf_guide`:

.. code-block:: python

    from yapcad import sdf
    from yapcad.text3d import text_field

    plate = sdf.rounded_box((50.0, 30.0, 4.0), 1.0)    # top face at z = 2
    letters = sdf.translate(text_field("V1", height=8.0, depth=1.0),
                            (-10.0, -4.0, 2.0))
    embossed = sdf.union(plate, letters)

Other helpers
=============

* ``text_to_polygons(text, height=5.0, spacing=1.0, font=None)``: the 2D
  outlines, as lists of points.
* ``find_system_font(name)``: a font's path, or ``None``.
* ``get_supported_characters()``: the block font's character set.
