# HXDesigner — QUASAR Phy-HX layer 5c (PicoGK / .NET)

The computational-geometry layer of Phy-HX: the **fluid voids are the
design and the wall is derived** (LEAP71 pattern 1, elevated to an
invariant), and the seal between the two sides is **proven on the
final solid**, never assumed from the construction.

Every geometric number arrives from the `phyhx-1` contract through
`PhyHXImport` (design vector read **by name**); the subcomponent
files carry **no geometric literals** and each declares the contract
block it builds (`// contract-block: <key>`) — both rules are CI
tests in `test_phyhx.py`.

```
src/HXDesigner/
  Parameters.cs        rule constants (named, marked) + derived sizes
  PhyHXImport.cs       phyhx-1 JSON -> parameters, by name
  CoreVoids.cs         surface_side : offset-strip channel fields
  Headers.cs           headers      : distributor strips + columns
  Ports.cs             manifolds    : teardrop ports + IO cuts
  WallShell.cs         core         : symmetric separation + shell
  PrintFeatures.cs     manufacturing: depowder web + IO supports
  Sealing.cs           S1..S5 (self-calibrating grid reader)
  ManufacturabilityCheck.cs   analytic AM rules (no mesh needed)
  ParityReport.cs      profile/parity/sealing/interference JSON
  F6All.cs             the whole F6 evidence set in one process
  HXBuilder.cs         Library.Go entry points (headless)
HXDesigner.Example/    the CLI (see validation/run_f6_gate.py)
```

Usage (from the repo root, after `dotnet build HXDesigner/HXDesigner.sln`):

```
dotnet <Example.dll> contract.json --profile-json            # no PicoGK runtime
dotnet <Example.dll> contract.json out/ 0.10 --patch 1,6,3 --f6-all
```

The F6 gate (`python validation/run_f6_gate.py`) runs the AM case
end to end: contract validation, analytic profile, S1–S5 on the
healthy solid, two sabotage variants that the checks must CATCH, the
void-area parity that F4 refused (payable only with the cell built
as the void), print-feature interference, and the dry print.
