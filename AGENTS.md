# Repository guidance

DspAtoms is a library of reusable audio algorithms. The shared guidelines are in the `deps/DspGuidelines` submodule. If that folder is empty, run `git submodule update --init` first.

- Follow the [general](deps/DspGuidelines/instructions/shared/general.instructions.md), [C and C++](deps/DspGuidelines/instructions/shared/c-cpp-guidelines.instructions.md), and [real-time audio](deps/DspGuidelines/instructions/shared/realtime-audio.instructions.md) guidelines.

## Layout

- `inc/DspAtoms/`: public headers. Include them as `"DspAtoms/<path>.h"`.
- `src/`: implementations and private headers.
- `test/`: behavioral tests. Fixtures go in `test/res/`.
- `docs/`: what each atom does, with its references.

## Rules

- Never depend on JUCE, a plugin format, a GUI, or a repository that uses this one.
- `CDspAtom` is the base class of everything that processes audio channels in place. Classes that derive from it, and their files, start with `Atom`, such as `CAtomEq` in `AtomEq.h`. Building blocks that do not derive from it have no such prefix.
- Everything is in the namespace `NDspAtoms`.
- Instantiate every atom for `float` and `double`.
- Tests are the only code that can use GoogleTest.
- Document each new atom in `docs/`.
