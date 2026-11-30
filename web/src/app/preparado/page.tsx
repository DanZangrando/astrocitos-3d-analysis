"use client";

import { useState } from "react";
import { BotonNapari, Cargando, Cifra, Tarjeta, Titulo } from "@/components/Comunes";
import { CurvasSholl, TablasEsqueleto, type DatosEsqueleto } from "@/components/Esqueleto";
import { SelectorPreparado } from "@/components/Selector";
import { Vista } from "@/components/Vista";
import { prep, type PreparadoDetalle } from "@/lib/api";
import { usePreparado } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

/** El mismo campo y plano en todos los pasos, con el crudo primero. */
const SECUENCIA: { titulo: string; fondo: string; capa: string | null; dims2?: boolean }[] = [
  { titulo: "Crudo", fondo: "compuesto", capa: null },
  { titulo: "01 · Otsu", fondo: "dapi", capa: "otsu" },
  { titulo: "02 · Cellpose", fondo: "dapi", capa: "cellpose" },
  { titulo: "03 · Con GFAP perinuclear", fondo: "gfap", capa: "gfap_filtrado" },
  { titulo: "03 · Finales (volumen)", fondo: "gfap", capa: "final" },
  { titulo: "04 · Esqueleto 2D", fondo: "gfap_2d", capa: "esqueleto", dims2: true },
];

export default function Preparado() {
  const [stem, elegir] = usePreparado();
  const { datos: d, error } = useJSON<PreparadoDetalle>(stem ? prep(stem) : null);
  const { datos: e } = useJSON<DatosEsqueleto>(stem ? `${prep(stem)}/esqueleto` : null);
  const [z, setZ] = useState<number | null>(null);
  const planos = (d?.metadatos.shape as number[] | undefined)?.[0] ?? 1;
  return (
    <div>
      <Titulo sub="Un preparado de la corrida oficial, paso a paso: las máscaras sobre el mismo campo y plano, los conteos, las tablas y Napari para revisar en 3D.">
        Análisis por preparado
      </Titulo>
      <SelectorPreparado stem={stem} elegir={elegir} />
      {!stem || !d ? <Cargando error={error} /> : (
        <div className="space-y-4">
          <div className="grid grid-cols-2 sm:grid-cols-5 gap-2">
            <Cifra etiqueta="Núcleos (Cellpose)" n={d.conteos.nucleos ?? "—"} />
            <Cifra etiqueta="Candidatos GFAP+" n={d.conteos.candidatos_gfap ?? "—"} />
            <Cifra etiqueta="Astrocitos finales" n={d.conteos.finales ?? "—"} />
            <Cifra etiqueta="Con esqueleto" n={d.conteos.esqueletos ?? "—"} />
            <Cifra etiqueta="Con Sholl" n={d.conteos.sholl ?? "—"} />
          </div>
          <Tarjeta titulo="Máscaras sobre el crudo" extra={
            <div className="flex flex-wrap items-center gap-2 text-sm">
              <label className="inline-flex items-center gap-1 text-xs"><input type="checkbox" checked={z === null} onChange={(ev) => setZ(ev.target.checked ? null : Math.floor(planos / 2))} />Proyección máxima</label>
              {z !== null && <><input type="range" min={0} max={planos - 1} value={z} onChange={(ev) => setZ(Number(ev.target.value))} aria-label="Plano Z" className="accent-[#6b2885] w-28" /><span className="cifras text-xs">{z + 1}/{planos}</span></>}
            </div>
          }>
            <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 gap-4">
              {SECUENCIA.map((s) => <Vista key={s.titulo} titulo={s.titulo} stem={stem} fondo={s.fondo} capa={s.capa} z={s.dims2 ? null : z} ancho={512} />)}
            </div>
            <p className="text-xs text-gray-600 mt-2">Vistas reducidas para mirar; las cifras salen de las tablas. El esqueleto se calcula en 2D y se muestra siempre sobre la proyección.</p>
            <div className="flex flex-wrap gap-3 mt-3"><BotonNapari stem={stem} modo="3d" /><BotonNapari stem={stem} modo="2d" /></div>
          </Tarjeta>
          {e && (
            <>
              <Tarjeta titulo="Perfiles de Sholl"><CurvasSholl filas={e.sholl} /></Tarjeta>
              <Tarjeta titulo="Tablas"><TablasEsqueleto e={e} /></Tarjeta>
            </>
          )}
          {d.procedencia && <Tarjeta titulo="Procedencia de la última corrida"><pre className="text-xs overflow-x-auto bg-gray-50 p-2 rounded">{JSON.stringify(d.procedencia, null, 1)}</pre></Tarjeta>}
          {!d.procedencia && <p className="text-xs text-gray-600">Estas salidas son de la app anterior (Streamlit) y no tienen procedencia: no se sabe con qué parámetros ni commit corrieron. Una corrida nueva desde la página Corrida la escribe en <code>{d.salida}/procedencia.json</code>.</p>}
        </div>
      )}
    </div>
  );
}
