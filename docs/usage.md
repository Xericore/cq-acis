# Usage

Install `cq-acis` as described in the [README](../README.md#installation).

## Parse and convert

`parse_sat_model(data)` accepts SAT or SMT text, as bytes or `str`, and returns
a `SatModel`. `parse_sab_model(data, source_id=...)` accepts binary bytes and
returns an `AcisModel`. Both models expose `bodies()`, `resolve()`, metadata,
diagnostics, and entities. The save formats of the text form are listed in
[SAT/SMT text support](sat-support.md).

```python
from pathlib import Path
from cq_acis import convert_model, parse_sat_model, to_cadquery

model = parse_sat_model(Path("model.sat").read_bytes())
shapes = convert_model(model)  # One shape per source body (CadQuery, or OCCT wrappers without it).
result = to_cadquery(model)    # CadQuery Workplane containing those shapes; needs cq-acis[cadquery].
```

For a SAT file, `import_sat_file(path)` combines parsing and conversion.
`import_sat_data(data)` does the same for SAT text or bytes. Binary input uses
`parse_sab_model()` followed by `convert_model()` or `to_cadquery()`; see
[SAB/ASM support](sab-support.md).

## OCCT shapes without CadQuery

`convert_model_occt(model)` returns one `TopoDS_Shape` per body and needs only
`OCP` (`cq-acis[occt]`). `CadQueryConverter(model, backend="occt")` exposes the
same conversion through lightweight wrappers whose `wrapped` attribute is the
OCCT shape and whose `Faces()`, `Edges()`, `Volume()`, `isValid()` and similar
accessors mirror CadQuery's. `backend="auto"`, the default of `convert_model()`
and of the converter, uses CadQuery when it is installed and OCCT otherwise;
`to_cadquery()` and `import_sat_*` always require `cq-acis[cadquery]`. The
accepted geometry and every check are identical across backends.

```python
from pathlib import Path
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from cq_acis import convert_model_occt, parse_sab_model

model = parse_sab_model(Path("model.sab").read_bytes(), source_id="model.sab")
for shape in convert_model_occt(model):
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, properties)
    print(properties.Mass())
```

## Errors and diagnostics

Unsupported records are retained as `RawEntity`. A successful parse is not a
guarantee that the model can form a complete shape. Inspect the `diagnostics`
of the model and retained raw records when assessing completeness. A text
model reports, for example, a save format that was not read from a file before
(`version.unverified`) and a header without a length unit (`units.unset`); see
the [list](sat-support.md#diagnostics).

```python
from cq_acis import CadQueryConversionError, convert_model

try:
    shapes = convert_model(model)
except CadQueryConversionError as error:
    print(error.code, str(error))
```

A converter instance also records what it relied on. `approximations` lists
every [stored B-spline fit](geometry-support.md#stored-b-spline-approximations)
used in place of a procedural ASM curve or surface; a body built with one is
derived geometry within the listed fit tolerance, not an exact copy.

```python
from cq_acis import CadQueryConverter

converter = CadQueryConverter(model)
shapes = converter.convert()
for item in converter.approximations:
    print(item["entity"], item["subtype"], item["fit_tolerance_mm"])
```

`CadQueryConversionError.code` identifies failures such as unsupported geometry,
trim mismatch, invalid faces, and open shells. A partially converted body is
not returned as a successful solid. See [geometry limits](geometry-support.md)
and the [model API](model-api.md) for raw data and diagnostic handling.

## Source faces of a converted shape (unreleased)

Attributes of a source face, such as a colour or a name that the writing
application attached, can be carried to the converted face.
`CadQueryConverter.source_faces(shape)` maps the faces of a shape that the
converter returned to the ACIS face entities they were built from. Keys are
the 1-based `TopExp.MapShapes` indices of the faces and values are entity
indices in `model.entities`. Sewing and the orientation fix of a solid with
void shells make new face shapes; the map follows both. A face that another
repair rebuilt has no entry.

```python
from cq_acis import BodyEntity, CadQueryConverter, RawEntity

converter = CadQueryConverter(model, backend="occt")
body = next(e for e in model.entities if isinstance(e, BodyEntity))
shape = converter.convert_body(body)
for position, entity in converter.source_faces(shape).items():
    attribute = model.entities[entity].raw.attributes  # first attribute of the face
    while not attribute.is_null:
        record = model.entities[attribute.index]
        raw = record if isinstance(record, RawEntity) else record.raw
        print(position, raw.type_name, raw.values[3:])
        attribute = raw.values[0]  # next attribute of the same owner
```

## Faces of a body that is not a solid

`convert_body()` returns a solid or raises. Some bodies have no solid to
return: a sheet body, such as the region or the surface of a drawing, whose
faces enclose no volume, and a body with a face or a seam that this package
cannot build. Since 0.4.7 `CadQueryConverter.convert_body_faces(body)` converts
the faces of such a body one at a time and returns them without sewing:

```python
from cq_acis import CadQueryConversionError, CadQueryConverter

converter = CadQueryConverter(model, backend="occt")
for body in model.bodies():
    try:
        shape = converter.convert_body(body)
    except CadQueryConversionError:
        result = converter.convert_body_faces(body)  # raises if no face can be built
        shape = result.shape                         # a Compound of faces
        for face, error in result.failures:          # faces that were left out
            print(face, error.code, str(error))
```

The result is a `BodyFaces` with three fields. `shape` is a Compound of the
faces that could be built, `faces` holds the entity indices of their source
faces in the order of the faces of the compound, and `failures` holds the
entity index and the `CadQueryConversionError` of every face that could not be
built. The faces are checked one by one as in a solid conversion, but nothing
is checked between them: they share no edges and the result has no volume. Use
it to show or measure the faces, not as a replacement for a solid.
`source_faces()` accepts the compound as well.

## Export and visual inspection

Use CadQuery's exporters on a converted shape:

```python
import cadquery as cq
from cq_acis import import_sat_file

shape = import_sat_file("model.sat").val()
assert shape.isValid()
cq.exporters.export(shape, "model.step", "STEP")
cq.exporters.export(shape, "model.stl", "STL")
cq.exporters.export(shape, "model.svg", "SVG")
```

Open STEP or STL files in a CAD viewer. For a model with multiple bodies, export
each shape returned by `convert_model()` to retain every body.

The repository includes [`examples/parse_sat.py`](../examples/parse_sat.py),
which prints body statistics and exports each body's STEP, STL, and SVG files.
After installing the source checkout, run these commands from its root:

```bash
python examples/parse_sat.py
python examples/parse_sat.py path/to/model.sat --output-dir /tmp/cq-acis-output
```

The default input is the repository's SAT cube fixture. The example and test
corpus are not included in the Python distributions. If the optional
`ocp_vscode` viewer is installed, use `python examples/parse_sat.py --show` for
interactive viewing.
