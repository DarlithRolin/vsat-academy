// Géométrie de pointage géostationnaire (modèle sphérique)
// Auteur : Darlith Rolin, VSAT Expert Academy
(function (g) {
  const RE = 6378.137, RS = 42164.0, C = 299792.458;
  const rad = d => d * Math.PI / 180, deg = r => r * 180 / Math.PI;
  function ecef(latDeg, lonDeg, r) {
    const la = rad(latDeg), lo = rad(lonDeg);
    return [r * Math.cos(la) * Math.cos(lo), r * Math.cos(la) * Math.sin(lo), r * Math.sin(la)];
  }
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const scl = (a, k) => [a[0] * k, a[1] * k, a[2] * k];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = a => Math.sqrt(dot(a, a));
  const unit = a => scl(a, 1 / norm(a));
  function enu(latDeg, lonDeg) {
    const la = rad(latDeg), lo = rad(lonDeg);
    return {
      e: [-Math.sin(lo), Math.cos(lo), 0],
      n: [-Math.sin(la) * Math.cos(lo), -Math.sin(la) * Math.sin(lo), Math.cos(la)],
      u: [Math.cos(la) * Math.cos(lo), Math.cos(la) * Math.sin(lo), Math.sin(la)]
    };
  }
  // Pointage d'un site vers un satellite géostationnaire
  function pointing(lat, lon, satLon) {
    const s = ecef(lat, lon, RE), sat = ecef(0, satLon, RS);
    const r = sub(sat, s), d = norm(r), dir = scl(r, 1 / d);
    const b = enu(lat, lon);
    let az = deg(Math.atan2(dot(dir, b.e), dot(dir, b.n)));
    if (az < 0) az += 360;
    const el = deg(Math.asin(dot(dir, b.u)));
    // Skew : angle entre la verticale locale et l'axe de polarisation V du satellite
    // (parallèle à l'axe de la Terre), projetés dans le plan perpendiculaire à la visée.
    const proj = v => sub(v, scl(dir, dot(v, dir)));
    const up = unit(proj(b.u)), pol = unit(proj([0, 0, 1]));
    let sk = deg(Math.atan2(dot(dir, cross(up, pol)), dot(up, pol)));
    if (sk > 90) sk -= 180; if (sk < -90) sk += 180;
    return { az, el, skew: sk, range: d, delayMs: d / C * 1000 };
  }
  // Direction (vecteur unitaire ENU) correspondant à un azimut et une élévation
  function dirFromAzEl(az, el) {
    const a = rad(az), e = rad(el);
    return [Math.cos(e) * Math.sin(a), Math.cos(e) * Math.cos(a), Math.sin(e)];
  }
  function angleBetween(az1, el1, az2, el2) {
    const v1 = dirFromAzEl(az1, el1), v2 = dirFromAzEl(az2, el2);
    return deg(Math.acos(Math.max(-1, Math.min(1, dot(v1, v2)))));
  }
  // Diagramme d'une ouverture circulaire (loi d'éclairement uniforme) : [2 J1(x)/x]^2
  function besselJ1(x) {
    const ax = Math.abs(x);
    if (ax < 8) {
      const y = x * x;
      const a = x * (72362614232.0 + y * (-7895059235.0 + y * (242396853.1 + y * (-2972611.439 + y * (15704.48260 + y * (-30.16036606))))));
      const b = 144725228442.0 + y * (2300535178.0 + y * (18583304.74 + y * (99447.43394 + y * (376.9991397 + y))));
      return a / b;
    }
    const z = 8 / ax, y = z * z, xx = ax - 2.356194491;
    const p = 1 + y * (0.183105e-2 + y * (-0.3516396496e-4 + y * (0.2457520174e-5 + y * (-0.240337019e-6))));
    const q = 0.04687499995 + y * (-0.2002690873e-3 + y * (0.8449199096e-5 + y * (-0.88228987e-6 + y * 0.105787412e-6)));
    const ans = Math.sqrt(0.636619772 / ax) * (Math.cos(xx) * p - z * Math.sin(xx) * q);
    return x < 0 ? -ans : ans;
  }
  function patternDb(offDeg, diamM, freqGHz) {
    const lambda = 0.299792458 / freqGHz;
    const x = Math.PI * diamM * Math.sin(rad(offDeg)) / lambda;
    if (Math.abs(x) < 1e-6) return 0;
    const v = 2 * besselJ1(x) / x;
    return Math.max(-45, 10 * Math.log10(v * v + 1e-9));
  }
  g.GEO = { pointing, angleBetween, patternDb, rad, deg };
})(window);
