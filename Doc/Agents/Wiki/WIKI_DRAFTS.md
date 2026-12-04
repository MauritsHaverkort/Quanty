# Wiki drafts

DokuWiki source for <https://www.quanty.org>, one file per page, named after the
page id (`documentation.getting_started.txt` is the page
`documentation:getting_started`). Every file is the whole page, built on the
live source with the change applied. Paste the whole file
into the page's edit box, and delete the file here once the page is saved.

See `WIKI_EDITING_WORKFLOW.md` for the workflow and the house style. The notes of the earlier
batches (what was checked and how) are in the git history of this file, up to
commit `ec5a6a39`, for the batch of 2026-11-16 up to `a6fa487a`, and for the batch of
2026-11-17 up to `d18b9abb`.


## Open pages

Batch of 2026-11-26, the Stevens operators (branch `StevensOperators`). Seven new pages,
no existing page changes: both namespaces list their pages with `indexmenu`, so no
index footer needs an entry. No images.

| file | page |
|---|---|
| `documentation.standard_operators.stevens_operators.txt` | the overview: definitions of the five normalizations, low order forms, remarks, the Ce³⁺ example with Operators. `indexmenu_n>14`, after "Atomic coulomb repulsion" (13) |
| `documentation.language_reference.functions.stevenso.txt` | `StevensO`, with the zero field splitting of a spin 1 as example |
| `documentation.language_reference.functions.stevensd.txt` | `StevensD` |
| `documentation.language_reference.functions.stevensz.txt` | `StevensZ` |
| `documentation.language_reference.functions.stevensc.txt` | `StevensC` |
| `documentation.language_reference.functions.stevensy.txt` | `StevensY` |
| `documentation.language_reference.functions.stevensprefactor.txt` | `StevensPrefactor` |

What was checked:

- Every example was run (exit 0) and its output pasted, last with the build that symmetrizes.
  The matrix examples build the spin matrices in the script, ordered from m = -S to S;
  checked that [Sx, Sy] = i Sz and that S+ raises m.
- The low order forms on the overview page (O20, O21, O2-2, O22, O40, O44), D(1,m) = Jx, Jy,
  Jz and C(1,m) were compared with the matrices of J = 5/2 (deviations below 5e-14).
- The Result block of the Ce³⁺ example shows only the lines the script prints; the progress
  lines of Eigensystem are left out. The energies are the analytic -2ζ - 240 B4, -2ζ + 120 B4
  and 3ζ/2 + (-1080, 120, 840) B4.
- The Hermiticity sentences on the function pages and the overview describe the symmetrization
  of the commit after `bf448269`; without it Eigensystem warns about the Ce³⁺ Hamiltonian.

Added 2026-12-03, the `Method` option of `ChangeType` (branch `BlockLanczosSpeed`, and
`Band`/`Dense` from the merged branch `ChainToPolesBand`). One existing page changes; no
images. Paste it only once `BlockLanczosSpeed` is in `develop`: the methods `"Lanczos"` and
`"RKPW"` exist only there.

| file | page |
|---|---|
| `documentation.language_reference.objects.responsefunction.functions.changetype.txt` | `ChangeType`: the option `Method` in the option list (tagged New in 0.9.1), a section Methods on Lanczos/RKPW and Band/Dense, a second example with both methods on twelve poles of rank one, and one sentence on RKPW and `NTriMax`. The rest is the live page unchanged |

What was checked:

- The live source was fetched with `?do=export_raw` on 2026-12-03 and edited; the page had no
  `Method` option at all, so `Band` and `Dense` (2026-11-30) are documented here too.
- The new example was run with the build of `743a7ef3` (exit 0) and its output pasted as it is,
  with the one "Reduce dimension" line the Lanczos prints. Transformed back to poles, the
  Lanczos chain of that example gives 32 poles, the closest 1.1e-14 apart, the RKPW chain 12.
- The times on the page: 33 s against 4 s for G0 of Ti 3d in SrTiO3 to `Nat` (1503 poles,
  block 5), measured on this Mac; 4 s and 30 MB against 7.6 min and 1.1 GB for Band and Dense
  from `DMFT.md`. The accuracies 1e-14 and 1e-13 are those of
  `TestScripts/Responsefunction/ChangeTypeRKPW.Quanty` and of the SrTiO3 case.
- The sentence that both methods give the chain in the same form follows `RKPWHermitianGauge`
  (later on 2026-12-03); the output of the example did not change with it.

Added 2026-12-04, `ResponseFunction.Trace` (branch `ResponseFunctionTrace`). One new page, no
images. Paste it only once that branch is in `develop`.

| file | page |
|---|---|
| `documentation.language_reference.objects.responsefunction.functions.trace.txt` | `Trace`: Tr(M G) as a list of poles, M optional; the cyclic property for M_l G M_r; an example with two orbitals, the trace, G(1,1) and the bonding orbital, and the trace of the same G as a `Nat` |

What was checked:

- The page has no live page to start from, nor has `rotate`; the layout is that of the
  `ChangeType` page (`indexmenu_n>999`, the table of contents with `indexmenu`). Not checked:
  whether `functions:start` of the response function lists its pages with `indexmenu` or by
  hand; the site refused the second fetch on 2026-12-04.
- The example was run with the build of the branch (exit 0) and its output pasted as it is,
  with the four "Reduce dimension" lines of the transformation to `Nat` and back.

## Version tags

The current tags are `New in 0.9.1` and `Modified in 0.9.1`, for everything that is
not in release 0.9.0 (tag `0.9.0`, 2026-10-03). How tags are written is in
`WIKI_EDITING_WORKFLOW.md`.

## Open points without a file

- ImpurityGreensFunction is not registered in Lua (commented out in `LuaInterface/ssp.cpp`), so
  it gets no page.
