"use client";

import { useMemo, useState } from "react";
import { fmt } from "@/lib/api";

export type Serie = { nombre: string; color: string; puntos: { x: number; y: number }[]; tenue?: boolean; ancho?: number };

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
export function Lineas({ series, ejeX, ejeY, alto = 300 }: { series: Serie[]; ejeX: string; ejeY: string; alto?: number }) {
  const ancho = 640;
  const m = { i: 50, d: 12, s: 10, b: 40 };
  const xs = series.flatMap((s) => s.puntos.map((p) => p.x));
  const ys = series.flatMap((s) => s.puntos.map((p) => p.y));
  if (!xs.length) return <p className="text-sm text-gray-500">Sin datos.</p>;
  const mx = marcasBonitas(Math.min(...xs), Math.max(...xs), 6);
  const my = marcasBonitas(0, Math.max(1, ...ys));
  const [x0, x1, y1] = [mx[0], mx[mx.length - 1], my[my.length - 1]];
  const px = (x: number) => m.i + ((x - x0) / (x1 - x0 || 1)) * (ancho - m.i - m.d);
  const py = (y: number) => alto - m.b - (y / (y1 || 1)) * (alto - m.s - m.b);
  const principales = series.filter((s) => !s.tenue);
  return (
    <div>
      {principales.length > 1 && (
        <ul className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-gray-700 mb-1">
          {principales.map((s) => <li key={s.nombre} className="flex items-center gap-1.5"><span className="inline-block w-3 h-0.5" style={{ background: s.color }} aria-hidden />{s.nombre}</li>)}
        </ul>
      )}
      <svg viewBox={`0 0 ${ancho} ${alto}`} className="w-full h-auto" role="img" aria-label={`${ejeY} según ${ejeX}`}>
        <Ejes {...{ ancho, alto, m, mx, my, px, py, ejeX, ejeY }} />
        {[...series.filter((s) => s.tenue), ...principales].map((s, i) => (
          <polyline key={`${s.nombre}${i}`} fill="none" stroke={s.color} strokeWidth={s.ancho ?? (s.tenue ? 1 : 2)} strokeOpacity={s.tenue ? 0.25 : 1}
            points={[...s.puntos].sort((a, b) => a.x - b.x).map((p) => `${px(p.x)},${py(p.y)}`).join(" ")} />
        ))}
      </svg>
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
