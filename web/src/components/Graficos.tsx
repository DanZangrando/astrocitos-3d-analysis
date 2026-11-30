"use client";

import { useMemo, useState } from "react";
import { fmt } from "@/lib/api";

export type Serie = {
  nombre: string; color: string; puntos: { x: number; y: number }[]; tenue?: boolean; ancho?: number;
  banda?: { x: number; y0: number; y1: number }[];
  /** Nombre visible al costado (en la columna de la derecha, a la altura del máximo de la curva). */
  rotulo?: string;
};

/** Reparte posiciones verticales para que los rótulos no se encimen: mínimo ``gap`` entre vecinos, dentro de [lo, hi]. */
export function separar(ys: number[], gap: number, lo: number, hi: number): number[] {
  const orden = ys.map((y, i) => ({ y, i })).sort((a, b) => a.y - b.y);
  const pos = orden.map((o) => o.y);
  for (let k = 0; k < pos.length; k++) pos[k] = Math.max(pos[k], k ? pos[k - 1] + gap : lo);
  if (pos.length && pos[pos.length - 1] > hi) {
    pos[pos.length - 1] = hi;
    for (let k = pos.length - 2; k >= 0; k--) pos[k] = Math.min(pos[k], pos[k + 1] - gap);
  }
  const salida = new Array(ys.length);
  orden.forEach((o, k) => { salida[o.i] = pos[k]; });
  return salida;
}

function marcasBonitas(min: number, max: number, n = 5): number[] {
  if (!Number.isFinite(min) || !Number.isFinite(max)) return [0, 1];
  if (max === min) max = min + 1;
  const paso0 = (max - min) / n;
  const mag = 10 ** Math.floor(Math.log10(paso0));
  const paso = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((m) => m >= paso0) ?? paso0;
  const salida = [];
  for (let v = Math.floor(min / paso) * paso; v <= max + paso * 0.999; v += paso) salida.push(Number(v.toFixed(6)));
  return salida;
}

function Ejes({ ancho, alto, m, mx, my, px, py, ejeX, ejeY, sinX = false }: {
  ancho: number; alto: number; m: { i: number; d: number; s: number; b: number }; mx: number[]; my: number[];
  px: (x: number) => number; py: (y: number) => number; ejeX: string; ejeY: string; sinX?: boolean;
}) {
  return (
    <g>
      {my.map((v) => (
        <g key={`y${v}`}>
          <line x1={m.i} x2={ancho - m.d} y1={py(v)} y2={py(v)} stroke="#eef0f3" />
          <text x={m.i - 6} y={py(v) + 4} textAnchor="end" fontSize="11" fill="#6b7280" className="cifras">{fmt(v)}</text>
        </g>
      ))}
      {!sinX && mx.map((v) => <text key={`x${v}`} x={px(v)} y={alto - m.b + 16} textAnchor="middle" fontSize="11" fill="#6b7280" className="cifras">{fmt(v)}</text>)}
      <text x={(ancho + m.i) / 2} y={alto - 6} textAnchor="middle" fontSize="12" fill="#374151">{ejeX}</text>
      <text x={12} y={(alto - m.b + m.s) / 2} textAnchor="middle" fontSize="12" fill="#374151" transform={`rotate(-90 12 ${(alto - m.b + m.s) / 2})`}>{ejeY}</text>
    </g>
  );
}

/** Curvas (Sholl). Las series tenues van detrás y sin leyenda. */
export function Lineas({ series, ejeX, ejeY, alto = 300, marcasX }: { series: Serie[]; ejeX: string; ejeY: string; alto?: number; marcasX?: (x: number) => string }) {
  const [foco, setFoco] = useState<string | null>(null);
  const ancho = 640;
  const conRotulos = series.some((s) => s.rotulo);
  const m = { i: 50, d: conRotulos ? 92 : 12, s: 10, b: 40 };
  const xs = series.flatMap((s) => s.puntos.map((p) => p.x));
  const ys = series.flatMap((s) => [...s.puntos.map((p) => p.y), ...(s.banda ?? []).flatMap((b) => [b.y0, b.y1])]).filter(Number.isFinite);
  if (!xs.length) return <p className="text-sm text-gray-500">Sin datos.</p>;
  const mx = marcasBonitas(Math.min(...xs), Math.max(...xs), 6);
  const my = marcasBonitas(Math.min(0, ...ys), Math.max(1, ...ys));
  const [x0, x1, y0, y1] = [mx[0], mx[mx.length - 1], my[0], my[my.length - 1]];
  const px = (x: number) => m.i + ((x - x0) / (x1 - x0 || 1)) * (ancho - m.i - m.d);
  const py = (y: number) => alto - m.b - ((y - y0) / (y1 - y0 || 1)) * (alto - m.s - m.b);
  const principales = series.filter((s) => !s.tenue);
  const enLeyenda = principales.filter((s) => !s.rotulo);
  const rotuladas = series.filter((s) => s.rotulo && s.puntos.length);
  const picos = rotuladas.map((s) => s.puntos.reduce((a, b) => (b.y > a.y ? b : a)));
  const yRot = separar(picos.map((p) => py(p.y)), 13, m.s + 4, alto - m.b);
  const xRot = ancho - m.d + 6;
  return (
    <div>
      {enLeyenda.length > 1 && (
        <ul className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-gray-700 mb-1">
          {enLeyenda.map((s) => <li key={s.nombre} className="flex items-center gap-1.5"><span className="inline-block w-3 h-0.5" style={{ background: s.color }} aria-hidden />{s.nombre}</li>)}
        </ul>
      )}
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY} según ${ejeX}`} onClick={() => setFoco(null)}>
        <Ejes {...{ ancho, alto, m, mx: marcasX ? [] : mx, my, px, py, ejeX, ejeY }} />
        {marcasX && mx.map((v) => <text key={`x${v}`} x={px(v)} y={alto - m.b + 16} textAnchor="middle" fontSize="11" fill="#6b7280" className="cifras">{marcasX(v)}</text>)}
        {y0 < 0 && <line x1={m.i} x2={ancho - m.d} y1={py(0)} y2={py(0)} stroke="#9ca3af" />}
        {series.filter((s) => s.banda?.length).map((s) => {
          const b = [...s.banda!].sort((a, c) => a.x - c.x);
          const pts = [...b.map((q) => `${px(q.x)},${py(q.y1)}`), ...[...b].reverse().map((q) => `${px(q.x)},${py(q.y0)}`)].join(" ");
          return <polygon key={`b${s.nombre}`} points={pts} fill={s.color} fillOpacity={0.12} stroke="none" />;
        })}
        {[...series.filter((s) => s.tenue), ...principales].map((s, i) => {
          const pts = [...s.puntos].sort((a, b) => a.x - b.x).map((p) => `${px(p.x)},${py(p.y)}`).join(" ");
          const activa = foco === s.nombre;
          const opacidad = s.tenue ? (foco ? (activa ? 1 : 0.15) : s.rotulo ? 0.5 : 0.25) : 1;
          return (
            <g key={`${s.nombre}${i}`}>
              <polyline fill="none" stroke={s.color} strokeWidth={activa ? 3 : s.ancho ?? (s.tenue ? 1 : 2)} strokeOpacity={opacidad} points={pts} />
              {s.rotulo && (
                <polyline fill="none" stroke="transparent" strokeWidth={10} points={pts} className="cursor-pointer"
                  onPointerEnter={() => setFoco(s.nombre)} onPointerLeave={() => setFoco(null)} onClick={(e) => { e.stopPropagation(); setFoco(activa ? null : s.nombre); }}>
                  <title>{s.rotulo}</title>
                </polyline>
              )}
            </g>
          );
        })}
        {rotuladas.map((s, k) => (
          <g key={`r${s.nombre}`} className="cursor-pointer" opacity={foco && foco !== s.nombre ? 0.35 : 1}
            onPointerEnter={() => setFoco(s.nombre)} onPointerLeave={() => setFoco(null)} onClick={(e) => { e.stopPropagation(); setFoco(foco === s.nombre ? null : s.nombre); }}>
            <line x1={px(picos[k].x)} y1={py(picos[k].y)} x2={xRot - 2} y2={yRot[k]} stroke={s.color} strokeOpacity={0.35} strokeDasharray="2 2" />
            <text x={xRot} y={yRot[k] + 3.5} fontSize="10" fontWeight={foco === s.nombre ? 700 : 500} fill={s.color}>{s.rotulo}</text>
          </g>
        ))}
      </svg>
      {conRotulos && (
        <ul className="sm:hidden flex flex-wrap gap-x-3 gap-y-1 text-xs mt-1" aria-label="Curvas rotuladas">
          {rotuladas.map((s) => (
            <li key={`l${s.nombre}`}><button type="button" onClick={() => setFoco(foco === s.nombre ? null : s.nombre)} aria-pressed={foco === s.nombre}
              className={`rounded px-1 ${foco === s.nombre ? "bg-gray-100 font-semibold" : ""}`} style={{ color: s.color }}>{s.rotulo}</button></li>
          ))}
        </ul>
      )}
      {conRotulos && <p className="text-xs text-gray-600" aria-live="polite">{foco ? <><strong>{series.find((s) => s.nombre === foco)?.rotulo}</strong> resaltado. Tocá de nuevo o fuera de la curva para soltarlo.</> : "Cada rótulo de la derecha nombra una curva fina, a la altura de su máximo. Pasá el cursor o tocá una curva o un rótulo para resaltarla."}</p>}
    </div>
  );
}

/** Histograma por categoría, apilado. Sólo cuenta valores para mirar la distribución. */
export function Histograma({ valores, ejeX, colores, cajas = 30, alto = 200 }: { valores: { v: number; c: string }[]; ejeX: string; colores: Record<string, string>; cajas?: number; alto?: number }) {
  const ancho = 640;
  const m = { i: 44, d: 12, s: 10, b: 40 };
  const finitos = valores.filter((x) => Number.isFinite(x.v));
  const datos = useMemo(() => {
    if (!finitos.length) return null;
    const lo = Math.min(...finitos.map((x) => x.v));
    const hi = Math.max(...finitos.map((x) => x.v));
    const w = (hi - lo || 1) / cajas;
    const cats = Object.keys(colores);
    const cuentas = Array.from({ length: cajas }, () => Object.fromEntries(cats.map((c) => [c, 0])) as Record<string, number>);
    finitos.forEach(({ v, c }) => { cuentas[Math.min(cajas - 1, Math.floor((v - lo) / w))][c] += 1; });
    return { lo, hi, w, cats, cuentas };
  }, [finitos, cajas, colores]);
  if (!datos) return <p className="text-sm text-gray-500">Sin datos.</p>;
  const max = Math.max(1, ...datos.cuentas.map((k) => Object.values(k).reduce((a, b) => a + b, 0)));
  const my = marcasBonitas(0, max, 4);
  const mx = marcasBonitas(datos.lo, datos.hi, 6).filter((v) => v >= datos.lo && v <= datos.hi);
  const px = (x: number) => m.i + ((x - datos.lo) / (datos.hi - datos.lo || 1)) * (ancho - m.i - m.d);
  const py = (y: number) => alto - m.b - (y / my[my.length - 1]) * (alto - m.s - m.b);
  const anchoCaja = (ancho - m.i - m.d) / cajas;
  return (
    <div>
      <ul className="flex flex-wrap gap-x-4 text-xs text-gray-700 mb-1">
        {datos.cats.map((c) => <li key={c} className="flex items-center gap-1.5"><span className="inline-block w-2.5 h-2.5 rounded-sm" style={{ background: colores[c] }} aria-hidden />{c}</li>)}
      </ul>
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`Distribución de ${ejeX}`}>
        <Ejes {...{ ancho, alto, m, mx, my, px, py, ejeX, ejeY: "Núcleos" }} />
        {datos.cuentas.map((k, i) => {
          let base = 0;
          return datos.cats.map((c) => {
            const y0 = base;
            base += k[c];
            return k[c] ? <rect key={`${i}${c}`} x={m.i + i * anchoCaja + 0.5} width={anchoCaja - 1} y={py(base)} height={py(y0) - py(base)} fill={colores[c]} /> : null;
          });
        })}
      </svg>
    </div>
  );
}

/** Barras horizontales simples (el embudo de núcleos a astrocitos). */
export function Barras({ filas }: { filas: { n: string; v: number | null | undefined; color?: string }[] }) {
  const max = Math.max(1, ...filas.map((f) => f.v ?? 0));
  return (
    <ul className="space-y-1.5 text-sm">
      {filas.map((f) => (
        <li key={f.n} className="grid grid-cols-[minmax(0,10rem)_1fr_3.5rem] items-center gap-2">
          <span className="text-gray-700 truncate">{f.n}</span>
          <span className="h-3 bg-gray-100 rounded"><span className="block h-full rounded" style={{ width: `${(100 * (f.v ?? 0)) / max}%`, background: f.color ?? "#6b2885" }} /></span>
          <span className="cifras text-right">{fmt(f.v, 0)}</span>
        </li>
      ))}
    </ul>
  );
}

type PuntoNivel = { grupo: string; valor: number | null; etiqueta: string; detalle: string };

/**
 * Tres niveles en el mismo eje: células en gris (detrás), mediana por preparado (círculo hueco) y media por carpeta
 * (rombo lleno). Sin barras de error ni p-valores: es una descripción.
 */
export function Niveles({ grupos, colores, nombres, celulas, preparados, carpetas, ejeY }: {
  grupos: string[]; colores: Record<string, string>; nombres: Record<string, string>;
  celulas: PuntoNivel[]; preparados: PuntoNivel[]; carpetas: PuntoNivel[]; ejeY: string;
}) {
  const [foco, setFoco] = useState<PuntoNivel | null>(null);
  const ancho = 640;
  const alto = 360;
  const m = { i: 56, d: 12, s: 12, b: 40 };
  const todos = [...celulas, ...preparados, ...carpetas].map((p) => p.valor).filter((v): v is number => v !== null && Number.isFinite(v));
  if (!todos.length) return <p className="text-sm text-gray-500">Esta métrica no tiene valores.</p>;
  const my = marcasBonitas(Math.min(0, ...todos), Math.max(...todos));
  const [y0, y1] = [my[0], my[my.length - 1]];
  const py = (y: number) => alto - m.b - ((y - y0) / (y1 - y0 || 1)) * (alto - m.s - m.b);
  const banda = (ancho - m.i - m.d) / grupos.length;
  const centro = (g: string) => m.i + banda * (grupos.indexOf(g) + 0.5);
  // Desplazamiento determinista (no aleatorio): la misma figura en cada carga.
  const jitter = (s: string, amp: number) => { let h = 0; for (const ch of s) h = (h * 31 + ch.charCodeAt(0)) | 0; return ((Math.abs(h) % 1000) / 1000 - 0.5) * amp; };
  return (
    <div>
      <ul className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-gray-700 mb-1">
        <li className="flex items-center gap-1.5"><svg width="10" height="10" aria-hidden><circle cx="5" cy="5" r="2.5" fill="#9ca3af" /></svg>Célula</li>
        <li className="flex items-center gap-1.5"><svg width="12" height="12" aria-hidden><circle cx="6" cy="6" r="4.5" fill="white" stroke="#374151" strokeWidth="1.5" /></svg>Mediana por preparado</li>
        <li className="flex items-center gap-1.5"><svg width="14" height="14" aria-hidden><rect x="3" y="3" width="8" height="8" transform="rotate(45 7 7)" fill="#374151" /></svg>Media por carpeta (de las medianas)</li>
      </ul>
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY}: células, preparados y carpetas por grupo`}>
        <Ejes {...{ ancho, alto, m, mx: [], my, px: () => 0, py, ejeX: "", ejeY }} sinX />
        {grupos.map((g) => <text key={g} x={centro(g)} y={alto - m.b + 18} textAnchor="middle" fontSize="12" fontWeight="600" fill={colores[g]}>{nombres[g] ?? g}</text>)}
        {celulas.map((p, i) => p.valor !== null && <circle key={`c${i}`} cx={centro(p.grupo) + jitter(p.etiqueta, banda * 0.6)} cy={py(p.valor)} r={2} fill="#9ca3af" fillOpacity={0.45} />)}
        {preparados.map((p, i) => p.valor !== null && (
          <circle key={`p${i}`} cx={centro(p.grupo) + jitter(p.etiqueta, banda * 0.35)} cy={py(p.valor)} r={5} fill="white" fillOpacity={0.7} stroke={colores[p.grupo]} strokeWidth={1.8}
            onPointerEnter={() => setFoco(p)} onPointerLeave={() => setFoco(null)} className="cursor-pointer"><title>{`${p.etiqueta}: ${fmt(p.valor)} (${p.detalle})`}</title></circle>
        ))}
        {carpetas.map((p, i) => {
          if (p.valor === null) return null;
          const x = centro(p.grupo) + jitter(p.etiqueta, banda * 0.2);
          const y = py(p.valor);
          return (
            <g key={`k${i}`} onPointerEnter={() => setFoco(p)} onPointerLeave={() => setFoco(null)} className="cursor-pointer">
              <rect x={x - 6} y={y - 6} width={12} height={12} transform={`rotate(45 ${x} ${y})`} fill={colores[p.grupo]} stroke="white" strokeWidth={1.5} />
              <title>{`${p.etiqueta}: ${fmt(p.valor)} (${p.detalle})`}</title>
            </g>
          );
        })}
      </svg>
      <p className="text-xs text-gray-600 min-h-[1.25rem]" aria-live="polite">{foco ? <><strong>{foco.etiqueta}</strong>: {fmt(foco.valor)} · {foco.detalle}</> : "Pasá el cursor por un círculo o un rombo para ver de qué preparado o carpeta es."}</p>
    </div>
  );
}


type ValorAnimalG = { grupo: string; animal: string; valor: number | null };
type ResumenGrupo = { media: number | null; ee: number | null; n: number };

/**
 * Un punto grande por animal (la unidad experimental), sobre las células en gris, con la media del grupo ± EE entre
 * animales. Las cifras vienen de la API; acá sólo se dibujan.
 */
export function PorAnimal({ grupos, colores, nombres, celulas, animales, resumen, ejeY, decimales = 1 }: {
  grupos: string[]; colores: Record<string, string>; nombres: Record<string, string>;
  celulas: { grupo: string; valor: number; etiqueta: string }[]; animales: ValorAnimalG[];
  resumen: Record<string, ResumenGrupo> | null | undefined; ejeY: string; decimales?: number;
}) {
  const [foco, setFoco] = useState<string | null>(null);
  const ancho = 640;
  const alto = 340;
  const m = { i: 56, d: 12, s: 12, b: 40 };
  const extremos = [...celulas.map((c) => c.valor), ...animales.map((a) => a.valor ?? NaN),
    ...grupos.flatMap((g) => { const r = resumen?.[g]; return r && r.media !== null ? [r.media - (r.ee ?? 0), r.media + (r.ee ?? 0)] : []; })].filter(Number.isFinite);
  if (!extremos.length) return <p className="text-sm text-gray-500">Esta métrica no tiene valores.</p>;
  const my = marcasBonitas(Math.min(0, ...extremos), Math.max(...extremos));
  const [y0, y1] = [my[0], my[my.length - 1]];
  const py = (y: number) => alto - m.b - ((y - y0) / (y1 - y0 || 1)) * (alto - m.s - m.b);
  const banda = (ancho - m.i - m.d) / grupos.length;
  const centro = (g: string) => m.i + banda * (grupos.indexOf(g) + 0.5);
  const jitter = (s: string, amp: number) => { let h = 0; for (const ch of s) h = (h * 31 + ch.charCodeAt(0)) | 0; return ((Math.abs(h) % 1000) / 1000 - 0.5) * amp; };
  // Animales en una columna fija por grupo y su nombre al lado, repartido para que no se encime.
  const validos = animales.filter((a) => a.valor !== null && Number.isFinite(a.valor));
  const yRot: Record<string, number> = {};
  grupos.forEach((g) => {
    const deG = validos.filter((a) => a.grupo === g);
    separar(deG.map((a) => py(a.valor as number)), 14, m.s + 4, alto - m.b - 2).forEach((y, k) => { yRot[deG[k].animal] = y; });
  });
  const xAnimal = (g: string) => centro(g) + banda * 0.16;
  const tieneEE = grupos.some((g) => resumen?.[g]?.ee !== null && resumen?.[g]?.ee !== undefined);
  return (
    <div>
      <ul className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-gray-700 mb-1">
        {celulas.length > 0 && <li className="flex items-center gap-1.5"><svg width="10" height="10" aria-hidden><circle cx="5" cy="5" r="2.5" fill="#9ca3af" /></svg>Célula (submuestra)</li>}
        <li className="flex items-center gap-1.5"><svg width="14" height="14" aria-hidden><circle cx="7" cy="7" r="6" fill="#374151" stroke="white" /></svg>Animal, con su nombre</li>
        <li className="flex items-center gap-1.5"><svg width="18" height="14" aria-hidden><line x1="2" x2="16" y1="7" y2="7" stroke="#111827" strokeWidth="2.5" />{tieneEE && <line x1="9" x2="9" y1="1" y2="13" stroke="#111827" />}</svg>{tieneEE ? "Media del grupo ± EE entre animales" : "Media del grupo"}</li>
      </ul>
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY}: un punto por animal`} onClick={() => setFoco(null)}>
        <Ejes {...{ ancho, alto, m, mx: [], my, px: () => 0, py, ejeX: "", ejeY }} sinX />
        {grupos.map((g) => <text key={g} x={centro(g)} y={alto - m.b + 18} textAnchor="middle" fontSize="12" fontWeight="600" fill={colores[g]}>{nombres[g] ?? g}</text>)}
        {celulas.map((c, i) => <circle key={`c${i}`} cx={centro(c.grupo) - banda * 0.2 + jitter(c.etiqueta, banda * 0.36)} cy={py(c.valor)} r={1.8} fill="#9ca3af" fillOpacity={0.35} />)}
        {grupos.map((g) => {
          const r = resumen?.[g];
          if (!r || r.media === null) return null;
          const x = centro(g) + banda * 0.04;
          return (
            <g key={`r${g}`}>
              {r.ee !== null && r.ee !== undefined && <line x1={x} x2={x} y1={py(r.media - r.ee)} y2={py(r.media + r.ee)} stroke="#111827" strokeWidth={1.5} />}
              <line x1={x - 12} x2={x + 12} y1={py(r.media)} y2={py(r.media)} stroke="#111827" strokeWidth={2.5} />
            </g>
          );
        })}
        {validos.map((a) => {
          const activo = foco === a.animal;
          const x = xAnimal(a.grupo);
          const y = py(a.valor as number);
          const elegir = (e: React.MouseEvent) => { e.stopPropagation(); setFoco(activo ? null : a.animal); };
          return (
            <g key={a.animal} className="cursor-pointer" onPointerEnter={() => setFoco(a.animal)} onPointerLeave={() => setFoco(null)} onClick={elegir}>
              <circle cx={x} cy={y} r={activo ? 9 : 7} fill={colores[a.grupo]} stroke="white" strokeWidth={1.5}><title>{`${a.animal}: ${fmt(a.valor, decimales)}`}</title></circle>
              {Math.abs(yRot[a.animal] - y) > 1 && <line x1={x + 8} y1={y} x2={x + 16} y2={yRot[a.animal]} stroke={colores[a.grupo]} strokeOpacity={0.5} />}
              <text x={x + 18} y={yRot[a.animal] + 3.5} fontSize="10.5" fontWeight={activo ? 700 : 500} fill={colores[a.grupo]}>{a.animal}</text>
            </g>
          );
        })}
      </svg>
      <ul className="sm:hidden flex flex-wrap gap-x-3 gap-y-1 text-xs mt-1 cifras" aria-label="Valor de cada animal">
        {validos.map((a) => <li key={`l${a.animal}`} style={{ color: colores[a.grupo] }}>{a.animal}: {fmt(a.valor, decimales)}</li>)}
      </ul>
      <p className="text-xs text-gray-600 min-h-[1.25rem]" aria-live="polite">{foco ? <><strong>{foco}</strong>: {fmt(validos.find((a) => a.animal === foco)?.valor, decimales)}</> : "Pasá el cursor o tocá un animal para ver su valor."}</p>
    </div>
  );
}

/** Dispersión de dos componentes: preparados de fondo (chicos, tenues) y animales (grandes, con nombre). */
export function Dispersion({ fondo, puntos, colores, ejeX, ejeY }: {
  fondo: { x: number; y: number; grupo: string }[]; puntos: { x: number; y: number; grupo: string; nombre: string }[];
  colores: Record<string, string>; ejeX: string; ejeY: string;
}) {
  const ancho = 640;
  const alto = 360;
  const m = { i: 50, d: 70, s: 12, b: 40 };
  const xs = [...fondo, ...puntos].map((p) => p.x).filter(Number.isFinite);
  const ys = [...fondo, ...puntos].map((p) => p.y).filter(Number.isFinite);
  if (!xs.length) return <p className="text-sm text-gray-500">Sin datos.</p>;
  const mx = marcasBonitas(Math.min(...xs), Math.max(...xs), 6);
  const my = marcasBonitas(Math.min(...ys), Math.max(...ys), 5);
  const px = (x: number) => m.i + ((x - mx[0]) / (mx[mx.length - 1] - mx[0] || 1)) * (ancho - m.i - m.d);
  const py = (y: number) => alto - m.b - ((y - my[0]) / (my[my.length - 1] - my[0] || 1)) * (alto - m.s - m.b);
  return (
    <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY} según ${ejeX}`}>
      <Ejes {...{ ancho, alto, m, mx, my, px, py, ejeX, ejeY }} />
      {fondo.map((p, i) => <circle key={`f${i}`} cx={px(p.x)} cy={py(p.y)} r={3} fill={colores[p.grupo]} fillOpacity={0.25} />)}
      {(() => {
        const yl = separar(puntos.map((p) => py(p.y)), 13, m.s + 4, alto - m.b - 2);
        return puntos.map((p, k) => (
          <g key={p.nombre}>
            <circle cx={px(p.x)} cy={py(p.y)} r={7.5} fill={colores[p.grupo]} stroke="white" strokeWidth={1.5}><title>{p.nombre}</title></circle>
            {Math.abs(yl[k] - py(p.y)) > 1 && <line x1={px(p.x) + 7} y1={py(p.y)} x2={px(p.x) + 12} y2={yl[k]} stroke={colores[p.grupo]} strokeOpacity={0.5} />}
            <text x={px(p.x) + 13} y={yl[k] + 3.5} fontSize="10" fill={colores[p.grupo]}>{p.nombre}</text>
          </g>
        ));
      })()}
    </svg>
  );
}

/** Un tono por animal dentro del color de su grupo, del más oscuro al más claro. Sólo para distinguirlos al mirar. */
export function tono(color: string, k: number, n: number): string {
  const c = color.replace("#", "");
  const rgb = [0, 2, 4].map((i) => parseInt(c.slice(i, i + 2), 16));
  const t = n > 1 ? -0.35 + (0.75 * k) / (n - 1) : 0; // de oscurecer 35 % a aclarar 40 %
  const mezcla = rgb.map((v) => Math.round(t < 0 ? v * (1 + t) : v + (255 - v) * t));
  return `#${mezcla.map((v) => v.toString(16).padStart(2, "0")).join("")}`;
}

/** Células como puntos chicos, coloreadas por animal, con la leyenda de animales visible. */
export function DispersionCelulas({ puntos, colorAnimal, ejeX, ejeY }: {
  puntos: { x: number; y: number; animal: string }[]; colorAnimal: Record<string, string>; ejeX: string; ejeY: string;
}) {
  const [foco, setFoco] = useState<string | null>(null);
  const ancho = 640;
  const alto = 380;
  const m = { i: 56, d: 12, s: 12, b: 40 };
  if (!puntos.length) return <p className="text-sm text-gray-500">Sin células con las dos variables.</p>;
  const xs = puntos.map((p) => p.x);
  const ys = puntos.map((p) => p.y);
  const mx = marcasBonitas(Math.min(0, ...xs), Math.max(...xs), 6);
  const my = marcasBonitas(Math.min(0, ...ys), Math.max(...ys), 5);
  const px = (x: number) => m.i + ((x - mx[0]) / (mx[mx.length - 1] - mx[0] || 1)) * (ancho - m.i - m.d);
  const py = (y: number) => alto - m.b - ((y - my[0]) / (my[my.length - 1] - my[0] || 1)) * (alto - m.s - m.b);
  const animales = Object.keys(colorAnimal);
  return (
    <div>
      <ul className="flex flex-wrap gap-x-3 gap-y-1 text-xs mb-1">
        {animales.map((a) => (
          <li key={a}>
            <button type="button" aria-pressed={foco === a} onClick={() => setFoco(foco === a ? null : a)} onPointerEnter={() => setFoco(a)} onPointerLeave={() => setFoco(null)}
              className={`inline-flex items-center gap-1.5 rounded px-1 ${foco === a ? "bg-gray-100 font-semibold" : ""}`} style={{ color: colorAnimal[a] }}>
              <span className="inline-block w-2.5 h-2.5 rounded-full" style={{ background: colorAnimal[a] }} aria-hidden />{a}
            </button>
          </li>
        ))}
      </ul>
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY} según ${ejeX}, por célula`}>
        <Ejes {...{ ancho, alto, m, mx, my, px, py, ejeX, ejeY }} />
        {puntos.map((p, i) => (
          <circle key={i} cx={px(p.x)} cy={py(p.y)} r={foco === p.animal ? 2.6 : 2} fill={colorAnimal[p.animal]}
            fillOpacity={foco ? (foco === p.animal ? 0.9 : 0.06) : 0.45} />
        ))}
      </svg>
      <p className="text-xs text-gray-600">Pasá el cursor o tocá un animal en la leyenda para ver sólo sus células.</p>
    </div>
  );
}
