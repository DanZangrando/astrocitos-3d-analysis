"use client";

import { Lineas, type Serie } from "./Graficos";
import { Tabla } from "./Comunes";
import type { Fila } from "@/lib/api";

export type DatosEsqueleto = { archivos: Record<string, string>; esqueleto: Fila[]; sholl_resumen: Fila[]; sholl: Fila[] };

export const COLUMNAS_ESQUELETO = [
  { k: "label", n: "Etiqueta", d: 0 }, { k: "total_branch_length_um", n: "Longitud total (µm)", d: 1 }, { k: "n_branches", n: "Ramas", d: 0 },
  { k: "n_junctions", n: "Uniones", d: 0 }, { k: "n_endpoints", n: "Terminaciones", d: 0 }, { k: "ramification_index", n: "Ramificación" },
  { k: "tortuosity_mean", n: "Tortuosidad" }, { k: "n_connected_components", n: "Componentes", d: 0 }, { k: "territory_area_um2", n: "Territorio (µm²)", d: 0 },
];
export const COLUMNAS_SHOLL = [
  { k: "label", n: "Etiqueta", d: 0 }, { k: "critical_radius_um", n: "Radio crítico (µm)", d: 1 }, { k: "peak_intersections", n: "Intersecciones máximas", d: 0 }, { k: "auc", n: "Área bajo la curva", d: 1 },
];

/** Una curva por célula, tal como está en sholl_2d.csv. */
export function CurvasSholl({ filas }: { filas: Fila[] }) {
  const porCelula = new Map<number, { x: number; y: number }[]>();
  filas.forEach((f) => {
    const k = Number(f.label);
    if (!porCelula.has(k)) porCelula.set(k, []);
    porCelula.get(k)!.push({ x: Number(f.radius_um), y: Number(f.intersections) });
  });
  const series: Serie[] = [...porCelula.entries()].map(([k, puntos]) => ({ nombre: `Célula ${k}`, color: "#6b2885", puntos, tenue: true, ancho: 1.2 }));
  return <Lineas series={series} ejeX="Radio desde el centro del núcleo (µm)" ejeY="Intersecciones" />;
}

export function TablasEsqueleto({ e }: { e: DatosEsqueleto }) {
  return (
    <div className="grid lg:grid-cols-2 gap-4">
      <div className="min-w-0">
        <h3 className="text-sm font-semibold mb-1">Topología por célula <code className="font-normal text-xs">{e.archivos.skeleton_summary}</code></h3>
        <Tabla filas={e.esqueleto} columnas={COLUMNAS_ESQUELETO} max={320} />
      </div>
      <div className="min-w-0">
        <h3 className="text-sm font-semibold mb-1">Sholl por célula <code className="font-normal text-xs">{e.archivos.sholl_summary}</code></h3>
        <Tabla filas={e.sholl_resumen} columnas={COLUMNAS_SHOLL} max={320} />
      </div>
    </div>
  );
}
