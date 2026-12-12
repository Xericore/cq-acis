# Test fixtures

These files are used by the Python regression suite. Like the rest of `tests/`
they are not part of the distribution archives.

## Self-generated

- `mitred_cylinder_700.sat`, `mitred_cylinder_20800.sab`: a solid written for
  this project and the same solid as stored in a drawing of the 2004 format.

## From the ACadSharp sample drawings

The `acadsharp_*` files are the ACIS data of two entities of the sample
drawings of [ACadSharp](https://github.com/DomCR/ACadSharp), which hold the
same drawing in every format version. ACadSharp is distributed under the MIT
License; its notice is preserved in [`ACadSharp-LICENSE`](ACadSharp-LICENSE).

| File | Source file | Entity | Content |
| --- | --- | --- | --- |
| `acadsharp_cube_21200.sab` | `samples/sample_AC1021.dwg` | 3DSOLID, handle `D65` | binary data, save version 21200 |
| `acadsharp_cube_21500.sab` | `samples/sample_AC1024.dwg` | 3DSOLID, handle `D65` | binary data, save version 21500 |
| `acadsharp_region_21200.sab` | `samples/sample_AC1021.dwg` | REGION, handle `D69` | binary data, save version 21200 |
| `acadsharp_cube_21200.sat` | `samples/sample_AC1021_ascii.dxf` | 3DSOLID, handle `D65` | text, save version 21200 |
| `acadsharp_cube_21500.sat` | `samples/sample_AC1024_ascii.dxf` | 3DSOLID, handle `D65` | text, save version 21500 |

The binary files are the bytes stored in the entity, unchanged. The text files
are the lines of the entity's group codes 1 and 3 after undoing the character
substitution of the DXF format, joined with line feeds.

The solid is a cube with an edge of 5 drawing units (inches); the region is a
planar polygon with seven edges.
