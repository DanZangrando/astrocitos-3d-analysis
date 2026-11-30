"use client";

import { Download } from "lucide-react";
import { useState } from "react";
import { Aviso, Cargando, Tabla, Tarjeta, Titulo } from "@/components/Comunes";
import { Lineas, Niveles, type Serie } from "@/components/Graficos";
import { fmt, type Comparacion as Datos, type Fila } from "@/lib/api";
import { useDatos } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

type Metrica = { clave: string; etiqueta: string; unidad: string; grupo: string };
const GRUPOS = ["CTL", "Hypoxia"];
const DESCARGAS = [
  { k: "celulas", n: "Por célula" }, { k: "preparados", n: "Por preparado (medianas)" }, { k: "carpetas", n: "Por carpeta (media de medianas)" },
  { k: "sholl_preparados", n: "Sholl medio por preparado" }, { k: "sholl_carpetas", n: "Sholl medio por carpeta" },
];

export default function Comparacion() {
  const { salud } = useDatos();
  const { datos: lista } = useJSON<{ metricas: Metrica[] }>("/api/comparacion/metricas");
  const [metrica, setMetrica] = useState("critical_radius_um");
  const { datos: d, error } = useJSON<Datos>(`/api/comparacion?metrica=${metrica}`);
  const { datos: sholl } = useJSON<{ carpetas: Fila[]; preparados: Fila[] }>("/api/comparacion/sholl");
  const colores = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.color ?? "#6b7280"]));
  const nombres = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.nombre ?? g]));
  const m = d?.metrica;
  const eje = m ? `${m.etiqueta}${m.unidad ? ` (${m.unidad})` : ""}` : "";
  const grupos = Array.from(new Set((lista?.metricas ?? []).map((x) => x.grupo)));

  const series: Serie[] = [];
  if (sholl) {
    const agrupar = (filas: Fila[], clave: string) => {
      const mapa = new Map<string, { grupo: string; puntos: { x: number; y: number }[] }>();
      filas.forEach((f) => {
        const k = String(f[clave]);
        if (!mapa.has(k)) mapa.set(k, { grupo: String(f.grupo), puntos: [] });
        mapa.get(k)!.puntos.push({ x: Number(f.radius_um), y: Number(f.intersections) });
      });
      return mapa;
    };
    agrupar(sholl.preparados, "preparado").forEach((v, k) => series.push({ nombre: k, color: colores[v.grupo], puntos: v.puntos, tenue: true, ancho: 1 }));
    agrupar(sholl.carpetas, "carpeta").forEach((v, k) => series.push({ nombre: `${nombres[v.grupo]} · ${k}`, color: colores[v.grupo], puntos: v.puntos, ancho: 2.2 }));
  }

  return (
    <div className="space-y-4">
      <Titulo sub="Descripción por nivel: cada célula, la mediana de cada preparado y la media de esas medianas en cada carpeta de data/raw. No hay pruebas de hipótesis en esta página.">
        Comparación entre grupos
      </Titulo>
      <Aviso tipo="aviso">
        <strong>La unidad experimental está en revisión</strong> (¿cada carpeta es un animal o una camada?). Hasta que se decida, las células no son réplicas independientes y no se muestran p-valores. Se ve cada nivel con su n.
      </Aviso>

      <Tarjeta titulo="Métrica">
        <div className="flex flex-wrap items-end gap-3 mb-3">
          <label className="flex flex-col gap-1 text-sm max-w-full">
            <span className="font-medium text-gray-700">Métrica</span>
            <select value={metrica} onChange={(e) => setMetrica(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white max-w-full">
              {grupos.map((g) => <optgroup key={g} label={g}>{lista!.metricas.filter((x) => x.grupo === g).map((x) => <option key={x.clave} value={x.clave}>{x.etiqueta}</option>)}</optgroup>)}
            </select>
          </label>
        </div>
        {!d ? <Cargando error={error} /> : (
          <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,22rem)] gap-4">
            <Niveles grupos={GRUPOS} colores={colores} nombres={nombres} ejeY={eje}
              celulas={d.celulas.map((c) => ({ grupo: c.grupo, valor: c.valor, etiqueta: `${c.preparado} #${c.label}`, detalle: `célula ${c.label} de ${c.preparado}` }))}
              preparados={d.preparados.map((p) => ({ grupo: p.grupo, valor: p.valor ?? null, etiqueta: p.preparado, detalle: `mediana de ${p.n_celulas} células · carpeta ${p.carpeta}` }))}
              carpetas={d.carpetas.map((c) => ({ grupo: c.grupo, valor: c.valor ?? null, etiqueta: c.carpeta, detalle: `media de ${c.n_preparados} preparados, ${c.n_celulas} células` }))} />
            <div className="space-y-3 min-w-0">
              <table className="text-sm w-full cifras">
                <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">n</th>{GRUPOS.map((g) => <th key={g} className="text-right" style={{ color: colores[g] }}>{nombres[g]}</th>)}</tr></thead>
                <tbody>
                  {(["carpetas", "preparados", "celulas"] as const).map((k) => (
                    <tr key={k} className="border-t border-gray-100"><td className="py-1">{{ carpetas: "Carpetas", preparados: "Preparados", celulas: "Células" }[k]}</td>{GRUPOS.map((g) => <td key={g} className="text-right">{d.n[g]?.[k] ?? 0}</td>)}</tr>
                  ))}
                </tbody>
              </table>
              <p className="text-xs text-gray-600">Sólo cuentan las células con valor en esta métrica. Cada preparado pesa lo mismo en su carpeta, tenga las células que tenga.</p>
              <Tabla max={260} filas={d.carpetas as unknown as Record<string, unknown>[]} columnas={[{ k: "carpeta", n: "Carpeta" }, { k: "n_preparados", n: "Prep.", d: 0 }, { k: "n_celulas", n: "Células", d: 0 }, { k: "valor", n: m?.unidad ? `Media (${m.unidad})` : "Media" }]} />
            </div>
          </div>
        )}
      </Tarjeta>

      <Tarjeta titulo="Curvas de Sholl medias">
        {!sholl ? <Cargando /> : <Lineas series={series} ejeX="Radio desde el centro del núcleo (µm)" ejeY="Intersecciones (media)" alto={320} />}
        <p className="text-xs text-gray-600 mt-1">Línea gruesa: media por carpeta de las curvas medias de sus preparados. Líneas finas: cada preparado (media de sus células). Sin bandas ni pruebas punto a punto.</p>
      </Tarjeta>

      <Tarjeta titulo="Descargar las tablas por nivel">
        <ul className="flex flex-wrap gap-2">
          {DESCARGAS.map((x) => (
            <li key={x.k}><a href={`/api/descargas/${x.k}.csv`} download className="inline-flex items-center gap-1.5 rounded-md border border-gray-300 px-3 py-1.5 text-sm hover:bg-gray-50"><Download size={14} aria-hidden />{x.n}</a></li>
          ))}
        </ul>
        <p className="text-xs text-gray-600 mt-2">Las tablas salen de <code>data/processed</code>: <code>skeletons/summary.csv</code>, <code>sholl_summary.csv</code>, <code>sholl_2d_native.csv</code> y <code>03_nucleus_metrics.csv</code> (sólo candidatos), unidas por etiqueta como en la app de Streamlit. {d && `${fmt(d.n.CTL.celulas + d.n.Hypoxia.celulas, 0)} células con valor en la métrica elegida.`}</p>
      </Tarjeta>
    </div>
  );
}
