# Symbolic ABC-RPV cross-check

Run in the QFTGen root with the package installed. The reference is the six
[one- and two-LSP CSVs](https://github.com/kys-sheng/abc-rpv/tree/933e3bfb11707c7375d76dc385b1c261c8722d15/data)
for LLE, LQD and UDD.

```bash
git clone https://github.com/kys-sheng/abc-rpv.git ../abc-rpv
git -C ../abc-rpv checkout 933e3bfb11707c7375d76dc385b1c261c8722d15
python validation/abc_rpv.py ../abc-rpv
```

The script exits nonzero on any difference. The JSON reports distinct
(category, parent or unordered parent pair, signature) keys. The checkout
revision is a target, so check out the pinned commit for reproducibility.

## What was compared

- Assume a single trilinear RPV coupling at a time in the small-coupling
  scenario. Use all independent generation assignments with unequal L indices
  in LLE and unequal D indices in UDD. The latter follows from the antisymmetric
  colour contraction of two commuting D superfields. Thus the literal
  `U D_3 D_3` and `U_3 D_3 D_3` table categories are excluded from the physics
  comparison. This restriction is imposed by the validation script.
- Compile SM plus one complex sfermion representation and a Majorana singlet
  for each scalar role. Keep SM Yukawas, the selected scalar-fermion-fermion
  operator and its flavour-diagonal bino-like interaction. Project actual
  weak contractions with QFTGen. The SM flavour doublets are aligned, with
  no additional mixing. Only vertex support matters.
- Direct decays use QFTGen's two-body decay table. Require gauge-mediated
  s-channel pair production from five-flavour proton partons before combining
  these decays. Include mixed weak partners. In ABC-RPV require zero cascade
  steps for a single decay, or at least one direct chain on each leg for a
  pair. Extra invisible emissions can give a cascade the same label.
- Use QFTGen's general `decay_trees` for a pure bino proxy with one
  virtual scalar. For UDD also compile a right-handed charged slepton
  proxy and its diagonal lepton-bino vertex. Select the all-SM leaves of
  a four-body decay through a virtual bino and squark. Compare the full
  ABC-RPV UDD right-handed light and tau slepton sets. For example,
  `U D_3 D` yields `bjjl` for e and `bjjT` for tau.
- Automatic BSM mediator discovery supplies the internal lines without
  mediator names. For UDD slepton pairs require an actual pp production
  channel and two four-body decays in the integrated catalogue. Compare
  all eight-particle SM final states for the specified pair. The eight
  distinct pair keys match the same reference set as the former
  conditional combination. Bino pairs remain conditional on production
  because the isolated slepton templates need not couple to partons.
- Compare charge-blind signatures, merging e and mu into l and u,d,c,s into j.
  Keep b, t and tau (T) undecayed. Any neutrinos give a single X (MET).
  No masses, rates, thresholds, interference or detector modelling enter.
- As a separate consistency check, compose all single-table signatures for
  identical parents and ABC's designated weak partners, including cascades
  and both excluded categories. The 4,970 distinct pair keys agree. This
  checks table composition only. Other cascades, general electroweakino
  mixing and relative importance of paths remain unvalidated.

## Common symbolic signatures

Each pair column groups final states by parent pair. A repeated parent label
includes conjugates. B denotes the bino proxy. Light generations are merged
after constructing the physical channels.

| Category | Single parent → signatures | Parent pair → signatures |
|---|---|---|
| `L L E` | `B` → `llX`<br>`e` → `lX`<br>`l` → `lX`<br>`nu` → `ll` | `B,B` → `llllX`<br>`e,e` → `llX`<br>`l,l` → `llX`<br>`l,nu` → `lllX`<br>`nu,nu` → `llll` |
| `L L E_3` | `B` → `TlX`<br>`l` → `TX`<br>`nu` → `Tl`<br>`tau` → `lX` | `B,B` → `TTllX`<br>`l,l` → `TTX`<br>`l,nu` → `TTlX`<br>`nu,nu` → `TTll`<br>`tau,tau` → `llX` |
| `L Q D` | `B` → `jjX`, `jjl`<br>`d` → `jX`, `jl`<br>`l` → `jj`<br>`nu` → `jj`<br>`q` → `jX`, `jl` | `B,B` → `jjjjX`, `jjjjlX`, `jjjjll`<br>`d,d` → `jjX`, `jjlX`, `jjll`<br>`l,l` → `jjjj`<br>`l,nu` → `jjjj`<br>`nu,nu` → `jjjj`<br>`q,q` → `jjX`, `jjlX`, `jjll` |
| `L Q D_3` | `B` → `bjX`, `bjl`<br>`b` → `jX`, `jl`<br>`l` → `bj`<br>`nu` → `bj`<br>`q` → `bX`, `bl` | `B,B` → `bbjjX`, `bbjjlX`, `bbjjll`<br>`b,b` → `jjX`, `jjlX`, `jjll`<br>`l,l` → `bbjj`<br>`l,nu` → `bbjj`<br>`nu,nu` → `bbjj`<br>`q,q` → `bbX`, `bblX`, `bbll` |
| `L Q_3 D` | `B` → `bjX`, `tjl`<br>`b_L` → `jX`<br>`d` → `bX`, `tl`<br>`l` → `tj`<br>`nu` → `bj`<br>`t_L` → `jl` | `B,B` → `bbjjX`, `tbjjlX`, `ttjjll`<br>`b_L,b_L` → `jjX`<br>`b_L,t_L` → `jjlX`<br>`d,d` → `bbX`, `tblX`, `ttll`<br>`l,l` → `ttjj`<br>`l,nu` → `tbjj`<br>`nu,nu` → `bbjj`<br>`t_L,t_L` → `jjll` |
| `L Q_3 D_3` | `B` → `bbX`, `tbl`<br>`b` → `bX`, `tl`<br>`b_L` → `bX`<br>`l` → `tb`<br>`nu` → `bb`<br>`t_L` → `bl` | `B,B` → `bbbbX`, `tbbblX`, `ttbbll`<br>`b,b` → `bbX`, `tblX`, `ttll`<br>`b_L,b_L` → `bbX`<br>`b_L,t_L` → `bblX`<br>`l,l` → `ttbb`<br>`l,nu` → `tbbb`<br>`nu,nu` → `bbbb`<br>`t_L,t_L` → `bbll` |
| `L_3 L E` | `B` → `TlX`, `llX`<br>`e` → `TX`, `lX`<br>`l` → `lX`<br>`nu` → `Tl`<br>`nu_tau` → `ll`<br>`tau_L` → `lX` | `B,B` → `TTllX`, `TlllX`, `llllX`<br>`e,e` → `TTX`, `TlX`, `llX`<br>`l,l` → `llX`<br>`l,nu` → `TllX`<br>`nu,nu` → `TTll`<br>`nu_tau,nu_tau` → `llll`<br>`nu_tau,tau_L` → `lllX`<br>`tau_L,tau_L` → `llX` |
| `L_3 L E_3` | `B` → `TTX`, `TlX`<br>`l` → `TX`<br>`nu` → `TT`<br>`nu_tau` → `Tl`<br>`tau` → `TX`, `lX`<br>`tau_L` → `TX` | `B,B` → `TTTTX`, `TTTlX`, `TTllX`<br>`l,l` → `TTX`<br>`l,nu` → `TTTX`<br>`nu,nu` → `TTTT`<br>`nu_tau,nu_tau` → `TTll`<br>`nu_tau,tau_L` → `TTlX`<br>`tau,tau` → `TTX`, `TlX`, `llX`<br>`tau_L,tau_L` → `TTX` |
| `L_3 Q D` | `B` → `jjT`, `jjX`<br>`d` → `jT`, `jX`<br>`nu_tau` → `jj`<br>`q` → `jT`, `jX`<br>`tau_L` → `jj` | `B,B` → `jjjjTT`, `jjjjTX`, `jjjjX`<br>`d,d` → `jjTT`, `jjTX`, `jjX`<br>`nu_tau,nu_tau` → `jjjj`<br>`nu_tau,tau_L` → `jjjj`<br>`q,q` → `jjTT`, `jjTX`, `jjX`<br>`tau_L,tau_L` → `jjjj` |
| `L_3 Q D_3` | `B` → `bjT`, `bjX`<br>`b` → `jT`, `jX`<br>`nu_tau` → `bj`<br>`q` → `bT`, `bX`<br>`tau_L` → `bj` | `B,B` → `bbjjTT`, `bbjjTX`, `bbjjX`<br>`b,b` → `jjTT`, `jjTX`, `jjX`<br>`nu_tau,nu_tau` → `bbjj`<br>`nu_tau,tau_L` → `bbjj`<br>`q,q` → `bbTT`, `bbTX`, `bbX`<br>`tau_L,tau_L` → `bbjj` |
| `L_3 Q_3 D` | `B` → `bjX`, `tjT`<br>`b_L` → `jX`<br>`d` → `bX`, `tT`<br>`nu_tau` → `bj`<br>`t_L` → `jT`<br>`tau_L` → `tj` | `B,B` → `bbjjX`, `tbjjTX`, `ttjjTT`<br>`b_L,b_L` → `jjX`<br>`b_L,t_L` → `jjTX`<br>`d,d` → `bbX`, `tbTX`, `ttTT`<br>`nu_tau,nu_tau` → `bbjj`<br>`nu_tau,tau_L` → `tbjj`<br>`t_L,t_L` → `jjTT`<br>`tau_L,tau_L` → `ttjj` |
| `L_3 Q_3 D_3` | `B` → `bbX`, `tbT`<br>`b` → `bX`, `tT`<br>`b_L` → `bX`<br>`nu_tau` → `bb`<br>`t_L` → `bT`<br>`tau_L` → `tb` | `B,B` → `bbbbX`, `tbbbTX`, `ttbbTT`<br>`b,b` → `bbX`, `tbTX`, `ttTT`<br>`b_L,b_L` → `bbX`<br>`b_L,t_L` → `bbTX`<br>`nu_tau,nu_tau` → `bbbb`<br>`nu_tau,tau_L` → `tbbb`<br>`t_L,t_L` → `bbTT`<br>`tau_L,tau_L` → `ttbb` |
| `U D D` | `B` → `jjj`<br>`d` → `jj`<br>`e` → `jjjl`<br>`tau` → `jjjT`<br>`u` → `jj` | `B,B` → `jjjjjj`<br>`d,d` → `jjjj`<br>`e,e` → `jjjjjjll`<br>`tau,tau` → `jjjjjjTT`<br>`u,u` → `jjjj` |
| `U D_3 D` | `B` → `bjj`<br>`b` → `jj`<br>`d` → `bj`<br>`e` → `bjjl`<br>`tau` → `bjjT`<br>`u` → `bj` | `B,B` → `bbjjjj`<br>`b,b` → `jjjj`<br>`d,d` → `bbjj`<br>`e,e` → `bbjjjjll`<br>`tau,tau` → `bbjjjjTT`<br>`u,u` → `bbjj` |
| `U_3 D D` | `B` → `tjj`<br>`d` → `tj`<br>`e` → `tjjl`<br>`t` → `jj`<br>`tau` → `tjjT` | `B,B` → `ttjjjj`<br>`d,d` → `ttjj`<br>`e,e` → `ttjjjjll`<br>`t,t` → `jjjj`<br>`tau,tau` → `ttjjjjTT` |
| `U_3 D_3 D` | `B` → `tbj`<br>`b` → `tj`<br>`d` → `tb`<br>`e` → `tbjl`<br>`t` → `bj`<br>`tau` → `tbjT` | `B,B` → `ttbbjj`<br>`b,b` → `ttjj`<br>`d,d` → `ttbb`<br>`e,e` → `ttbbjjll`<br>`t,t` → `bbjj`<br>`tau,tau` → `ttbbjjTT` |
