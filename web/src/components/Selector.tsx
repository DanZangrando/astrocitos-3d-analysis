"use client";

import { useDatos } from "@/lib/contexto";
import { Grupo } from "./Comunes";

/** Preparados agrupados por grupo y carpeta de data/raw. */
export function SelectorPreparado({ stem, elegir }: { stem: string | null; elegir: (s: string) => void }) {
  const { preparados, salud } = useDatos();
  const actual = preparados.find((p) => p.stem === stem);
  const grupos = Array.from(new Set(preparados.map((p) => `${p.grupo}|${p.carpeta}`)));
  return (
    <div className="flex flex-wrap items-end gap-3 mb-4">
      <label className="flex flex-col gap-1 text-sm min-w-0 max-w-full">
        <span className="text-gray-700 font-medium">Preparado</span>
        <select value={stem ?? ""} onChange={(e) => elegir(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white max-w-full sm:max-w-xl text-sm">
          {grupos.map((g) => {
            const [grupo, carpeta] = g.split("|");
            return (
              <optgroup key={g} label={`${salud?.grupos[grupo]?.nombre ?? grupo} · ${carpeta}`}>
                {preparados.filter((p) => p.grupo === grupo && p.carpeta === carpeta).map((p) => <option key={p.stem} value={p.stem}>{p.stem}</option>)}
              </optgroup>
            );
          })}
        </select>
      </label>
      {actual && (
        <div className="flex flex-wrap items-center gap-2 text-xs text-gray-600 pb-1.5 min-w-0">
          <Grupo grupo={actual.grupo} />
          <span>Carpeta <strong>{actual.carpeta}</strong></span>
          <code className="text-[0.7rem] bg-gray-100 px-1 rounded">{actual.archivo}</code>
        </div>
      )}
    </div>
  );
}
