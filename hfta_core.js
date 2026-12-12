// hfta_core.js — JavaScript port of the OpenYTWCore terrain engine (openHFTA, 0BSD),
// itself a reimplementation of N6BV's HFTA core. Structure, constants, path families and
// quirks are kept as in the Fortran so results can be checked against openHFTA.
// Units inside the core: feet, MHz, radians (as in the original).
//
// hftaCore(dgFt, hgFt, hantFt, fMHz, epsr, sigma, antType, diffDisable, phases, f32)
//   dgFt, hgFt : profile distance/height in feet, JS arrays starting at distance 0 (max 148 pts)
//   hantFt     : up to 4 antenna heights above the first profile point (feet); 0 = unused
//   antType    : 1=Dipole 2=2el 3=3el 4=4el 5=5el 6=6el 7=8el
//   phases     : array of 4 values, 1 = 0 deg, -1 = 180 deg
//   f32        : true -> round every assignment to float32 (to mimic the Fortran REAL*4 build)
//   opts.utdTh : UTD magnitude threshold below which diffracted rays are dropped.
//                0.1 = HFTA/openHFTA (default). 0.01 removes the deep-shadow truncation
//                (diffraction converges; see README), at about +45 % CPU.
// returns Float64Array(140): pattern in dBi at 0.25..35.0 deg (0.25 deg steps)
(function (root) {
'use strict';

function hftaCore(dgIn, hgIn, hantIn, FREQ_IN, EPSR_IN, SIG_IN, antType, diffDisable, phasesIn, f32, dbg) {
  dbg = dbg || {};
  const UTD_THR = dbg.utdTh != null ? dbg.utdTh : 0.1;
  const r = f32 ? Math.fround : (x) => x;
  const PI = r(3.141593), TWO_PI = r(PI * 2), UTD_TH = r(UTD_THR), DEG2RAD = r(PI / 180), HALF_PI = r(PI / 2);
  const PI_ATN = r(3.1415927);
  const C001 = r(0.001), C01 = r(0.01), C1 = r(0.1), C0044 = r(0.0044), C05 = r(0.05);
  const nint = (x) => (x >= 0 ? Math.floor(x + 0.5) : -Math.floor(-x + 0.5));
  const itrunc = Math.trunc;

  function ATN4(X, Y) {
    X = r(X); Y = r(Y);
    if (X === 0) { if (Y !== 0) return r(PI_ATN * 0.5 * Y / Math.abs(Y)); return 0; }
    let a = r(Math.atan(Y / X));
    if (a < 0) { if (X < 0) return r(PI_ATN + a); }
    else { if (X + Y < 0) return r(a - PI_ATN); }
    return a;
  }

  // ---------------- inputs (Fortran 0:150 arrays, data from index 1) ----------------
  const DG0 = new Float64Array(152), HG0 = new Float64Array(152);
  const nIn = Math.min(dgIn.length, 148);
  for (let i = 0; i < nIn; i++) { DG0[i + 1] = r(dgIn[i]); HG0[i + 1] = r(hgIn[i]); }
  const Habs = [0, r(Math.abs(hantIn[0] || 0)), r(Math.abs(hantIn[1] || 0)), r(Math.abs(hantIn[2] || 0)), r(Math.abs(hantIn[3] || 0))];
  const AntPhase = [phasesIn[0] || 1, phasesIn[1] || 1, phasesIn[2] || 1, phasesIn[3] || 1];
  const FREQ = r(FREQ_IN), EPSR = r(EPSR_IN), SIGC = r(SIG_IN);

  let BW = 90, GF = 1.281;
  switch (antType) {
    case 1: BW = 90; GF = 1.281; break; case 2: BW = 70; GF = 1.884; break;
    case 3: BW = 65; GF = 2.239; break; case 4: BW = 60; GF = 2.661; break;
    case 5: BW = 55; GF = 2.985; break; case 6: BW = 50; GF = 3.548; break;
    case 7: BW = 45; GF = 3.981; break;
  }
  GF = r(GF);
  const LAMBDA_FT = r(983.5712 / FREQ), k = r((PI * 2) / LAMBDA_FT), L8 = r(LAMBDA_FT * 0.125);
  const NORM = r(60 / BW);

  // ---------------- FRESNEL (horizontal pol.) ----------------
  function FRESNEL(ang, ampIn, phIn) {
    const a = Math.abs(ang);
    const emc = r(EPSR - Math.cos(a) * Math.cos(a));
    const eim = r(-((SIGC * 18000) / FREQ));
    const sm = r(Math.sqrt(Math.sqrt(eim * eim + emc * emc)));
    const ph2 = r(ATN4(emc, eim) / 2);
    const nr = r(Math.sin(a) - Math.cos(ph2) * sm), ni = r(-(Math.sin(ph2) * sm));
    const na = r(Math.sqrt(ni * ni + nr * nr)), narg = ATN4(nr, ni);
    const dr = r(Math.cos(ph2) * sm + Math.sin(a)), di = r(Math.sin(ph2) * sm);
    const da = r(Math.sqrt(dr * dr + di * di)), darg = ATN4(dr, di);
    return [r(r(na / da) * ampIn), r(r(narg - darg) + phIn)];
  }

  // ---------------- FFCT / WD / YUTD ----------------
  const TB = [0, 0.3, 0.5, 0.69999999, 1.0, 1.5, 2.3, 4.0, 5.5].map(r);
  const TLr = [0, 0, 0.5195, 0.3355, 0.2187, 0.127, 0.0638, 0.024599999, 0.0093].map(r);
  const TLi = [0, 0, 0.0024999999, -0.065499999, -0.0757, -0.068, -0.0506, -0.0296, -0.0163].map(r);
  const THr = [0, 0.5729, 0.6768, 0.7439, 0.80949998, 0.873, 0.924, 0.96579999, 0.9797].map(r);
  const THi = [0, 0.26769999, 0.2682, 0.2549, 0.2322, 0.1982, 0.1577, 0.1073, 0.0828].map(r);
  function FFCT(X) {
    const xa = Math.abs(X); let re, im;
    if (xa <= 5.5) {
      if (xa <= 0.3) {
        const c = Math.cos(xa), s = Math.sin(xa);
        const pr = 1.253 * Math.sqrt(xa) - 0.6667 * xa * xa, pi = 1.253 * Math.sqrt(xa) - 2.0 * xa;
        re = r(c * pr - s * pi); im = r(c * pi + s * pr);
      } else {
        let idx = 2; for (; idx <= 7; idx++) { if (xa < TB[idx]) break; }
        const d = xa - TB[idx]; re = r(d * TLr[idx] + THr[idx]); im = r(d * TLi[idx] + THi[idx]);
      }
    } else { re = r(-(0.75 / xa) / xa + 1.0); im = r(0.5 / xa); }
    if (X < 0) im = -im;
    return [re, im];
  }
  const WDc = r(0.056269769), INV2PI = r(0.15915494);
  const T4r = new Float64Array(5), T4i = new Float64Array(5);
  function WD(L, PHR, PhiP, n) {
    if (n - 0.5 >= r(0.001)) {
      const TPL = r(TWO_PI * L), INVn = r(1 / n);
      let psi = r(PHR - PhiP);
      const sr = r(-WDc / n), si = r(WDc / n); // WD_const/(n*1)
      let parity = 1, t = 0;
      for (;;) {
        for (;;) {
          t++;
          const frac = r((psi * INV2PI + parity * 0.5) * INVn);
          const N = itrunc((frac < 0 ? -0.5 : 0.5) + frac);
          const delta = r(N * TWO_PI * n - psi);
          const apm = r(Math.cos(delta * 0.5) * Math.cos(delta * 0.5) * 2);
          const X = r(apm * TPL);
          const ps = r(psi * parity + PI);
          let wr = 0, wi = 0;
          if (Math.abs(X) >= 1e-10) {
            const F = FFCT(X), tn = Math.tan(ps * 0.5 * INVn);
            wr = r(F[0] / tn); wi = r(F[1] / tn);
          } else {
            if (Math.abs(Math.cos(ps * 0.5 * INVn)) >= 0.001) {
              const sg = (ps < 0 ? -1 : 1) * Math.sqrt(TPL);
              let ar = r(sg * 1.7725), ai = r(sg * 1.7725);
              const q = (PI - delta * parity) * TPL; // times (0,2j)
              ar = r(n * ar); ai = r(n * (ai - 2 * q));
              wr = ar; wi = ai;
            }
          }
          parity = -parity;
          T4r[t] = r(sr * wr - si * wi); T4i[t] = r(sr * wi + si * wr);
          if (parity >= 0) break;
        }
        psi = r(PHR + PhiP);
        if (t > 3) break;
      }
    } else { for (let t = 1; t <= 4; t++) { T4r[t] = 0; T4i[t] = 0; } }
  }
  function YUTD(L, PhiP, Incl, PHR) {
    const LN = r(983.84998 / FREQ), n = r(2 - Incl / PI);
    WD(L, PHR, PhiP, n);
    let sr = r((T4r[1] + T4r[2]) - (T4r[3] + T4r[4])), si = r((T4i[1] + T4i[2]) - (T4i[3] + T4i[4]));
    const sc = Math.sqrt(LN) / Math.sqrt(LN * L);
    sr = r(sr * sc); si = r(si * sc);
    let mag = r(Math.hypot(sr, si));
    if (PhiP <= DEG2RAD * 10) mag = r(mag / 2);
    return [mag, ATN4(sr, si)];
  }
  function ANGIN(S1, S2, Inc) {
    const Incl = S1 < 0 ? r(Math.abs(S1) + PI + S2) : r(PI - Math.abs(S1) + S2);
    const PhiP = r(S1 - Inc);
    const PHR = r(TWO_PI - Incl - DEG2RAD * 0.25);
    const st = S2 > S1 ? r(TWO_PI - Incl - DEG2RAD * 30) : r(PI - PhiP - DEG2RAD * 10);
    const NSteps = itrunc(4 * Math.abs(PHR / DEG2RAD - st / DEG2RAD));
    return [Incl, PhiP, PHR, NSteps];
  }
  function ANGHORIZ(S, P) { return S < 0 ? r(PI - (Math.abs(S) + P)) : r(PI - (P - Math.abs(S))); }

  // ---------------- working profile ----------------
  const DG = new Float64Array(152), HG = new Float64Array(152);
  let ScanIdx;
  for (ScanIdx = 2; ScanIdx <= 150; ScanIdx++) if (DG0[ScanIdx] === 0) break;
  let LastPointIdx = ScanIdx - 1, KeepIdx = 2;
  DG[1] = DG0[1]; HG[1] = HG0[1]; DG[2] = DG0[2]; HG[2] = HG0[2];
  if (DG[LastPointIdx] <= 99999) { LastPointIdx = ScanIdx; DG0[ScanIdx] = 100000; HG0[LastPointIdx] = HG0[LastPointIdx - 1]; }
  for (let M = 2; M <= LastPointIdx + 1; M++) {
    if (M + 1 <= LastPointIdx) {
      if (L8 <= Math.abs(HG0[M] - HG[KeepIdx])) { KeepIdx++; DG[KeepIdx] = DG0[M]; HG[KeepIdx] = HG0[M]; }
    }
  }
  HG[KeepIdx + 1] = HG0[LastPointIdx]; DG[KeepIdx + 1] = DG0[LastPointIdx];
  const NPS = KeepIdx + 1;

  // ---------------- elements ----------------
  let NE;
  if (Habs[2] === 0 && Habs[3] === 0 && Habs[4] === 0) NE = 1;
  else if (Habs[2] !== 0 && Habs[3] === 0 && Habs[4] === 0) NE = 2;
  else if (Habs[3] !== 0 && Habs[4] === 0) NE = 3; else NE = 4;
  const SCALE = r(GF * r(1 / Math.sqrt(NE)));

  const Ego_r = new Float64Array(182), Ego_i = new Float64Array(182);
  const Ed_r = new Float64Array(182), Ed_i = new Float64Array(182);
  const IsDiff = new Int8Array(202), DiffPtIdx = new Int32Array(202);
  const DiffPh0 = [null, new Float64Array(202), new Float64Array(202), new Float64Array(202), new Float64Array(202)];
  const FAngle = [null, new Float64Array(202), new Float64Array(202), new Float64Array(202), new Float64Array(202)];
  const OFF = 220;
  const RayH = new Float64Array(401), ElemAmp = [null, new Float64Array(401), new Float64Array(401), new Float64Array(401), new Float64Array(401)];
  const ElemPh = [null, new Float64Array(401), new Float64Array(401), new Float64Array(401), new Float64Array(401)];

  // ---------------- REFL ----------------
  // st: {ReflAmp} carries the caller's by-reference variable (unchanged when no segment is traced)
  function REFL(I0, I1, A0, H0, FinalPhase, ReflAmpPrev) {
    let MadeItOut = false, MadeHit = false, RayHeight = 0, RayAngle = A0, Ph = FinalPhase, Hc = H0, Tot = 0, ReflAmp = ReflAmpPrev;
    for (let I = I0 + 1; I <= I1; I++) {
      RayHeight = r(Math.tan(RayAngle) * (DG[I] - DG[I - 1]) + Hc);
      if (RayHeight + C001 > HG[I]) {
        const sl = r((DG[I] - DG[I - 1]) / Math.cos(RayAngle));
        Tot = r(sl + Tot); Ph = r(sl * k + Ph); ReflAmp = 1;
      } else {
        const ss = (DG[I] - DG[I - 1] === 0) ? 0 : r((HG[I] - HG[I - 1]) / (DG[I] - DG[I - 1]));
        const al = r((Hc - HG[I - 1]) / (ss - Math.tan(RayAngle)));
        let sl = r(al / Math.cos(RayAngle));
        Ph = r(sl * k + Ph);
        const rpd = r(al + DG[I - 1]); Tot = r(rpd + Tot);
        const rph = r(ss * al + HG[I - 1]);
        const sa = ATN4(DG[I] - DG[I - 1], HG[I] - HG[I - 1]);
        RayAngle = r(sa * 2 - RayAngle);
        if (Math.abs(RayAngle) >= HALF_PI) { RayAngle = -HALF_PI; MadeItOut = false; break; }
        sl = r((DG[I] - DG[I - 1] - al) / Math.cos(RayAngle));
        RayHeight = r(Math.sin(RayAngle) * sl + rph);
        Tot = r(sl + Tot); Ph = r(sl * k + Ph);
        const fr = FRESNEL(RayAngle, 1, Ph); ReflAmp = fr[0]; Ph = fr[1];
      }
      if (I1 === I && HG[I1] + C01 < RayHeight) MadeItOut = true;
      if (I1 === I && Math.abs(RayHeight - HG[I1]) < C01 && !MadeItOut) MadeHit = true;
      Hc = RayHeight;
    }
    return { ReflAmp, Ph, RayHeight, RayAngle, Tot, MadeItOut, MadeHit };
  }

  function addDiff(idx, ph, amp) { Ed_r[idx] = r(Ed_r[idx] + Math.cos(ph) * amp); Ed_i[idx] = r(Ed_i[idx] + Math.sin(ph) * amp); }

  // shared locals (Fortran routine-scope variables)
  let ReflAmp = 0, HtRay = 0, TotSlantFt = 0, Slpe1 = 0, Slpe2 = 0;

  // ---------------- diffraction: edge detection + single edge ----------------
  if (diffDisable !== 1) {
    let ND = 0;
    for (let M = 1; M <= NPS; M++) {
      if (M > 1 && NPS >= M + 1) {
        const A1 = r(ATN4(DG[M] - DG[M - 1], HG[M] - HG[M - 1]) / DEG2RAD);
        const A2 = r(ATN4(DG[M + 1] - DG[M], HG[M + 1] - HG[M]) / DEG2RAD);
        const SegLen = r(Math.sqrt((HG[M + 1] - HG[M]) * (HG[M + 1] - HG[M]) + (DG[M + 1] - DG[M]) * (DG[M + 1] - DG[M])));
        if (Math.abs(A2 - A1) > DEG2RAD * 0.5 && SegLen > LAMBDA_FT * C01 && M > 1) {
          if (DG[M] < 9999 || SegLen / LAMBDA_FT <= 20 || A1 !== 0 || A2 !== 0) {
            IsDiff[M] = 1; ND++; DiffPtIdx[ND] = M;
          }
          elemLoop:
          for (let E = 1; E <= NE; E++) {
            const LA = ATN4(DG[M], HG[M] - (HG[1] + Habs[E]));
            let Hc = r(HG[1] + Habs[E]);
            for (let S = 1; S <= M; S++) {
              HtRay = r(Hc + Math.tan(LA) * (DG[S] - DG[S - 1]));
              if (dbg.log && dbg.los) dbg.log.push(`LOS ${M} ${E} ${S} ${HtRay.toFixed(4)} ${HG[S].toFixed(4)}`);
              if (HtRay + C001 < HG[S]) continue elemLoop;
              Hc = HtRay;
            }
            let PhaseToM = 0;
            if (AntPhase[E - 1] === -1) PhaseToM = r((DG[M] / Math.cos(LA)) * k + PI);
            else if (AntPhase[E - 1] === 1) PhaseToM = r((DG[M] / Math.cos(LA)) * k);
            const AEDW = r((DG[M] / Math.cos(LA)) / LAMBDA_FT);
            FAngle[E][M] = LA; DiffPh0[E][M] = PhaseToM;
            const EG = r(Math.cos(LA * NORM) * SCALE);
            Slpe1 = ATN4(DG[M] - DG[M - 1], HG[M] - HG[M - 1]);
            Slpe2 = ATN4(DG[M + 1] - DG[M], HG[M + 1] - HG[M]);
            let [Incl, PhiP, PHR, NSteps] = ANGIN(Slpe1, Slpe2, LA);
            if (dbg.log) dbg.log.push(`ED ${M} ${E} ${NSteps} ${LA.toFixed(6)} ${Incl.toFixed(6)} ${PhiP.toFixed(6)} ${PHR.toFixed(6)} ${AEDW.toFixed(6)}`);
            const step = r(-(DEG2RAD * 0.25));
            for (let s = 1; s <= NSteps; s++) {
              PHR = r(step + PHR);
              const [mag, uph] = YUTD(AEDW, PhiP, Incl, PHR);
              if (mag >= UTD_TH) {
                let OF = r(mag * EG);
                const PW = r(PhaseToM - uph);
                const PHRF = ANGHORIZ(Slpe1, PHR);
                if (PHRF <= HALF_PI) {
                  const o = REFL(M, NPS, PHRF, HG[M], PW, ReflAmp);
                  ReflAmp = o.ReflAmp; HtRay = o.RayHeight; TotSlantFt = o.Tot;
                  OF = r(ReflAmp * OF);
                  if (o.MadeItOut) {
                    const AI = nint(r((o.RayAngle * 4) / DEG2RAD));
                    if (0 <= o.RayAngle && o.RayAngle <= DEG2RAD * 35) {
                      const FP = r(o.Ph - k * HtRay * Math.sin((AI * DEG2RAD) / 4));
                      addDiff(AI, FP, OF);
                    }
                  }
                }
              }
            }
          }
        }
        if (NPS - 2 < M) break;
      }
    }

    // ---------------- DIFFDIFF ----------------
    if (!dbg.noDD) for (let E = 1; E <= NE; E++) {
      for (let e1 = 1; e1 <= ND; e1++) {
        for (let e2 = e1 + 1; e2 <= ND; e2++) {
          const P1 = DiffPtIdx[e1], P2 = DiffPtIdx[e2];
          if (P2 - P1 === 1) continue;
          const E12 = ATN4(DG[P2] - DG[P1], HG[P2] - HG[P1]);
          if (DiffPh0[E][P1] > 0) {
            const t = REFL(P1, P2, E12, HG[P1], 0, ReflAmp);
            ReflAmp = t.ReflAmp;
            const Sl12 = t.Tot;
            if (t.MadeHit) {
              const EG = r(Math.cos(NORM * FAngle[E][P1]) * SCALE);
              const s1a = ATN4(DG[P1] - DG[P1 - 1], HG[P1] - HG[P1 - 1]);
              const s2a = ATN4(DG[P1 + 1] - DG[P1], HG[P1 + 1] - HG[P1]);
              let [Inc1, PhiP1] = ANGIN(s1a, s2a, FAngle[E][P1]);
              let PHR1 = s1a < 0 ? r(PI - E12 - Math.abs(s1a)) : r(Math.abs(s1a) + PI - E12);
              const L1 = r(r(DiffPh0[E][P1] / k) / LAMBDA_FT);
              const [m1, p1] = YUTD(L1, PhiP1, Inc1, PHR1);
              const A1 = r(m1 * EG);
              const PA1 = r(DiffPh0[E][P1] - p1);
              const s1b = ATN4(DG[P2] - DG[P2 - 1], HG[P2] - HG[P2 - 1]);
              const s2b = ATN4(DG[P2 + 1] - DG[P2], HG[P2 + 1] - HG[P2]);
              let [Inc2, PhiP2, PHR2, NS2] = ANGIN(s1b, s2b, E12);
              const step = r(-(DEG2RAD * 0.25));
              const L12 = r(Sl12 / LAMBDA_FT);
              for (let s = 1; s <= NS2; s++) {
                PHR2 = r(step + PHR2);
                const [m2, p2] = YUTD(L12, PhiP2, Inc2, PHR2);
                const PAE2 = r(k * Sl12 + PA1 - p2);
                if (m2 >= UTD_TH) {
                  const AA = r(m2 * A1);
                  const PHRF2 = ANGHORIZ(s1b, PHR2);
                  const o = REFL(P2, NPS, PHRF2, HG[P2], PAE2, ReflAmp);
                  ReflAmp = o.ReflAmp;
                  const OF2 = r(ReflAmp * AA);
                  if (o.MadeItOut) {
                    const AI = nint(r((o.RayAngle * 4) / DEG2RAD));
                    if (o.RayAngle <= DEG2RAD * 35 && o.RayAngle >= 0 && m2 > UTD_TH) {
                      const FP = r(o.Ph - k * o.RayHeight * Math.sin((AI * DEG2RAD) / 4));
                      addDiff(AI, FP, OF2);
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
    // DRD is gated off (ProcessFlag = 1) in HFTA GUI runs: not ported.
  }

  // ---------------- GO sweep with reflection-diffraction ----------------
  let ReflPhase = 0, PhaseWork = 0, ReflGainSaved = 0;
  for (let E = 1; E <= NE; E++) {
    let RDHitIdx = 1;
    launch:
    for (let L = -220; L <= 140; L++) {
      const Li = L + OFF;
      let AOR = r((L * DEG2RAD) / 4);
      let RHC = r(HG[1] + Habs[E]);
      ElemAmp[E][Li] = r(Math.cos(AOR * NORM) * SCALE);
      ElemPh[E][Li] = AntPhase[E - 1] === 1 ? 0 : PI;
      segLoop:
      for (let M = 2; M <= NPS; M++) {
        let FoundRD = 0;
        RayH[Li] = r(Math.tan(AOR) * (DG[M] - DG[M - 1]) + RHC);
        if (RayH[Li] > HG[M]) {
          const sl = r((DG[M] - DG[M - 1]) / Math.cos(AOR));
          ElemPh[E][Li] = r(ElemPh[E][Li] + k * sl);
        } else {
          const SS = r((HG[M] - HG[M - 1]) / (DG[M] - DG[M - 1]));
          const RO = r((RHC - HG[M - 1]) / (SS - Math.tan(AOR)));
          let sl = r(RO / Math.cos(AOR));
          ElemPh[E][Li] = r(ElemPh[E][Li] + k * sl);
          const RPH = r(SS * RO + HG[M - 1]);
          const SA = ATN4(DG[M] - DG[M - 1], HG[M] - HG[M - 1]);
          AOR = r(SA * 2 - AOR);
          if (AOR >= HALF_PI) { AOR = r(-(DEG2RAD * 90)); break segLoop; }
          sl = r((DG[M] - DG[M - 1] - RO) / Math.cos(AOR));
          RayH[Li] = r(Math.sin(AOR) * sl + RPH);
          PhaseWork = r(k * sl + ElemPh[E][Li]);
          const fr = FRESNEL(AOR, ElemAmp[E][Li], PhaseWork);
          ReflGainSaved = fr[0]; ReflPhase = fr[1];
          ElemPh[E][Li] = ReflPhase;
          let RHP = RayH[Li];
          let Ipt = 0, RHPred = 0;
          if (!dbg.noRD && RDHitIdx < M) {
            for (Ipt = M + 1; Ipt <= NPS; Ipt++) {
              RHPred = r(Math.tan(AOR) * (DG[Ipt] - DG[Ipt - 1]) + RHP);
              if (Math.abs(RHPred - HG[Ipt]) < 100) {
                if (IsDiff[Ipt] === 1) { FoundRD = 1; RDHitIdx = Ipt; break; }
              }
              RHP = RHPred;
            }
          }
          if (FoundRD === 1) {
            FoundRD = 0;
            let Coarse = 0, AdjSign = 1, Iter = 0;
            let RA0 = r((L / 4) * DEG2RAD);
            const LastErr = r(Math.abs(RHPred - HG[Ipt]));
            let RayAngle, NextRH = 0, LastRAB = 0;
            for (;;) { // label 703
              RayAngle = RA0;
              let RH = r(HG[1] + Habs[E]);
              let PAcc = 0; TotSlantFt = 0; LastRAB = 0;
              for (let S = 2; S <= Ipt; S++) {
                NextRH = r(Math.tan(RayAngle) * (DG[S] - DG[S - 1]) + RH);
                if (NextRH > HG[S]) {
                  const ssl = r((DG[S] - DG[S - 1]) / Math.cos(RayAngle));
                  TotSlantFt = r(ssl + TotSlantFt); PAcc = r(ssl * k + PAcc);
                } else {
                  const sgs = r((HG[S] - HG[S - 1]) / (DG[S] - DG[S - 1]));
                  const al = r((RH - HG[S - 1]) / (sgs - Math.tan(RayAngle)));
                  let ssl = r(al / Math.cos(RayAngle));
                  TotSlantFt = r(ssl + TotSlantFt); PAcc = r(ssl * k + PAcc);
                  const hai = r(sgs * al + HG[S - 1]);
                  const sga = ATN4(DG[S] - DG[S - 1], HG[S] - HG[S - 1]);
                  RayAngle = r(sga * 2 - RayAngle);
                  if (S <= Ipt - 1) LastRAB = RayAngle;
                  if (RayAngle >= HALF_PI) { RayAngle = r(-(DEG2RAD * 90)); continue; }
                  ssl = r(((DG[S] - DG[S - 1]) - al) / Math.cos(RayAngle));
                  TotSlantFt = r(ssl + TotSlantFt); PAcc = r(ssl * k + PAcc);
                  PhaseWork = PAcc;
                  const f2 = FRESNEL(RayAngle, ReflGainSaved, PhaseWork);
                  ReflPhase = f2[1];
                  ElemAmp[E][Li] = f2[0];
                  NextRH = r(Math.sin(RayAngle) * ssl + hai);
                }
                RH = NextRH;
              }
              const err = Math.abs(NextRH - HG[Ipt]);
              if (err > C1) {
                if (LastErr < err) AdjSign = -1;
                if (Coarse === 0 && err > 10) RA0 = r(RA0 - r(AdjSign * C05 * DEG2RAD));
                else RA0 = r(RA0 - r(AdjSign * C001 * DEG2RAD));
                if (err > 1000) continue segLoop;            // CYCLE (terrain-segment loop)
                Iter++;
                const SAT = ATN4(DG[Ipt] - DG[Ipt - 1], HG[Ipt] - HG[Ipt - 1]);
                if (SAT <= 0) continue segLoop;
                if (Iter <= 10000) continue;                  // GOTO 703
                continue segLoop;
              }
              break;
            }
            // converged
            const EG = r(Math.cos(RA0 * NORM) * SCALE);
            const PTE = AntPhase[E - 1] === -1 ? r(((k * TotSlantFt + ReflPhase) - PhaseWork) + PI) : r((k * TotSlantFt + ReflPhase) - PhaseWork);
            AOR = RA0;
            Slpe1 = ATN4(DG[Ipt] - DG[Ipt - 1], HG[Ipt] - HG[Ipt - 1]);
            Slpe2 = ATN4(DG[Ipt + 1] - DG[Ipt], HG[Ipt + 1] - HG[Ipt]);
            let [Incl, PhiP, PHR, NSteps] = ANGIN(Slpe1, Slpe2, LastRAB);
            const DS = r(DG[Ipt] / Math.cos(FAngle[E][Ipt]));
            const TSW = r(TotSlantFt / LAMBDA_FT);
            if (Math.abs(TotSlantFt - DS) < LAMBDA_FT * C1) {
              if (Math.abs(RA0) - Math.abs(FAngle[E][Ipt]) < C0044) continue segLoop;
            }
            const step = r(-(DEG2RAD * 0.25));
            for (let s = 1; s <= NSteps; s++) {
              PHR = r(step + PHR);
              const [mag, uph] = YUTD(TSW, PhiP, Incl, PHR);
              if (mag >= UTD_TH) {
                let OF = r(mag * EG);
                const PA = r(PTE - uph);
                const PHRF = ANGHORIZ(Slpe1, PHR);
                if (PHRF <= HALF_PI) {
                  const o = REFL(Ipt, NPS, PHRF, HG[Ipt], PA, ReflAmp);
                  ReflAmp = o.ReflAmp; ReflPhase = o.Ph; TotSlantFt = o.Tot; HtRay = o.RayHeight;
                  OF = r(ReflAmp * OF);
                  const AI = nint(r((o.RayAngle * 4) / DEG2RAD));
                  if (0 <= o.RayAngle && o.RayAngle <= DEG2RAD * 35) {
                    const FP = r(ReflPhase - Math.sin((AI * DEG2RAD) / 4) * k * HtRay);
                    addDiff(AI, FP, OF);
                  }
                }
              }
            }
            ElemAmp[E][Li] = 0;
            continue launch;
          }
        }
        RHC = RayH[Li];
      }
      const AI = nint(r((AOR * 4) / DEG2RAD));
      ElemPh[E][Li] = r(ElemPh[E][Li] - Math.sin((AI * DEG2RAD) / 4) * k * RayH[Li]);
      const FPG = ElemPh[E][Li];
      if (0 <= AI && AI <= 181) {
        Ego_r[AI] = r(Ego_r[AI] + Math.cos(FPG) * ElemAmp[E][Li]);
        Ego_i[AI] = r(Ego_i[AI] + Math.sin(FPG) * ElemAmp[E][Li]);
      }
    }
  }

  // ---------------- synthesis ----------------
  const Mag = new Float64Array(184);
  for (let q = 1; q <= 180; q++) {
    let er = r(Ego_r[q] + Ed_r[q]), ei = r(Ego_i[q] + Ed_i[q]);
    if (Math.hypot(er, ei) <= 0.0001) { er = 0.0001; ei = 0.0001; }
    Mag[q] = r(Math.hypot(er, ei));
  }
  const out = new Float64Array(140);
  for (let s = 1; s <= 140; s++) {
    if (s > 2) out[s - 1] = r(20 * Math.log10((Mag[s - 2] + Mag[s - 1] + Mag[s] + Mag[s + 1] + Mag[s + 2]) / 5));
    else if (s === 2) out[1] = r(20 * Math.log10((Mag[1] + Mag[2] + Mag[3]) / 3));
    else out[0] = -30;
  }
  out[0] = -30; out[1] = -30;
  return out;
}

root.hftaCore = hftaCore;
if (typeof module !== 'undefined') module.exports = { hftaCore };
})(typeof self !== 'undefined' ? self : this);
