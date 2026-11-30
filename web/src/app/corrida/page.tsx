"use client";

import { Play } from "lucide-react";
import { useEffect, useState } from "react";
import { Aviso, Boton, Cargando, Tarjeta, Titulo } from "@/components/Comunes";
import { Progreso } from "@/components/Calibrar";
import { enviar, fmt, pedir, type Tarea } from "@/lib/api";
import { useDatos } from "@/lib/contexto";

/** La corrida oficial: con los parámetros oficiales, sobre data/processed. Lotes por grupo, como "Recalcular por ámbito" en Streamlit. */
export default function Corrida() {
  const { preparados, pasos, salud, recargar } = useDatos();
  const [ambito, setAmbito] = useState<"preparado" | "CTL" | "Hypoxia" | "todos">("todos");
  const [stem, setStem] = useState<string>("");
  const [desde, setDesde] = useState<"01" | "02" | "03" | "04">("04");
  const [tareas, setTareas] = useState<Tarea[] | null>(null);
  const [error, setError] = useState<string | null>(null);
  const objetivo = ambito === "preparado" ? preparados.filter((p) => p.stem === stem) : ambito === "todos" ? preparados : preparados.filter((p) => p.grupo === ambito);
  const corriendo = tareas?.some((t) => t.estado === "en_cola" || t.estado === "corriendo");
  useEffect(() => { if (!stem && preparados.length) setStem(preparados[0].stem); }, [preparados, stem]);
  useEffect(() => {
    let vivo = true;
    let reloj: ReturnType<typeof setTimeout>;
    const mirar = () => pedir<Tarea[]>("/api/tareas").then((t) => {
      if (!vivo) return;
      setTareas(t);
      if (t.some((x) => x.estado === "en_cola" || x.estado === "corriendo")) reloj = setTimeout(mirar, 2000); else recargar();
    }).catch((e) => vivo && setError(String(e)));
    mirar();
    return () => { vivo = false; clearTimeout(reloj); };
  }, [recargar, tareas?.length]);
  const lanzar = async () => {
    if (!window.confirm(`Esto recalcula desde el paso ${desde} y SOBRESCRIBE data/processed en ${objetivo.length} preparado(s), con los parámetros oficiales. ¿Seguir?`)) return;
    setError(null);
    try {
      const t = await enviar<Tarea>("/api/tareas", { destino: "oficial", desde, preparados: objetivo.map((p) => p.stem) });
      setTareas((ts) => [t, ...(ts ?? [])]);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    }
  };
  const oficiales = pasos?.oficiales ?? {};
  return (
    <div className="space-y-4">
      <Titulo sub="Recalcula la corrida oficial en data/processed con los parámetros oficiales. Corre en segundo plano, de a una tarea por vez, y se puede cerrar la página.">
        Corrida oficial
      </Titulo>
      <div className="grid lg:grid-cols-2 gap-4">
        <Tarjeta titulo="Lanzar">
          <div className="space-y-3 text-sm">
            <fieldset className="flex flex-wrap gap-3">
              <legend className="font-medium text-gray-700 mb-1">Ámbito</legend>
              {(["preparado", "CTL", "Hypoxia", "todos"] as const).map((a) => (
                <label key={a} className="inline-flex items-center gap-1"><input type="radio" name="ambito" checked={ambito === a} onChange={() => setAmbito(a)} />{a === "preparado" ? "Un preparado" : a === "todos" ? "Todos" : salud?.grupos[a]?.nombre ?? a}</label>
              ))}
            </fieldset>
            {ambito === "preparado" && (
              <select value={stem} onChange={(e) => setStem(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white max-w-full">
                {preparados.map((p) => <option key={p.stem}>{p.stem}</option>)}
              </select>
            )}
            <label className="flex flex-col gap-1 max-w-xs">
              <span className="font-medium text-gray-700">Desde el paso</span>
              <select value={desde} onChange={(e) => setDesde(e.target.value as typeof desde)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white">
                {(pasos?.pasos ?? []).filter((p) => p.numero !== "00").map((p) => <option key={p.numero} value={p.numero} disabled={p.necesita_cellpose && salud?.cellpose === false}>{p.numero} · {p.titulo}</option>)}
              </select>
            </label>
            {salud && !salud.cellpose && <Aviso tipo="nota">Sin Cellpose en este entorno: se puede recalcular desde el paso 03.</Aviso>}
            <Boton onClick={lanzar} disabled={!objetivo.length || Boolean(corriendo)}><Play size={14} aria-hidden />Recalcular {objetivo.length} preparado(s)</Boton>
            {error && <Aviso tipo="mal">{error}</Aviso>}
            <p className="text-xs text-gray-600">El paso 03 tarda unos minutos por preparado (mide cada núcleo en 3D). Cada salida nueva deja <code>procedencia.json</code> con parámetros, commit, hash de la imagen y versiones.</p>
          </div>
        </Tarjeta>
        <Tarjeta titulo={`Parámetros oficiales (${pasos?.archivo ?? ""})`}>
          {!pasos ? <Cargando /> : (
            <dl className="text-sm grid grid-cols-[minmax(0,1fr)_auto] gap-x-3 gap-y-0.5 cifras">
              {pasos.pasos.flatMap((p) => p.parametros).map((p) => (
                <div key={p.clave} className="contents"><dt className="text-gray-700 truncate" title={p.clave}>{p.etiqueta}</dt><dd className="text-right">{typeof oficiales[p.clave] === "boolean" ? (oficiales[p.clave] ? "sí" : "no") : fmt(oficiales[p.clave], 4)} {p.unidad}</dd></div>
              ))}
            </dl>
          )}
        </Tarjeta>
      </div>
      <Tarjeta titulo="Tareas recientes">
        {!tareas ? <Cargando error={error} /> : !tareas.length ? <p className="text-sm text-gray-500">Todavía no hay tareas.</p> : (
          <ul className="space-y-4">
            {tareas.map((t) => (
              <li key={t.id} className="border-t border-gray-100 pt-3 first:border-0 first:pt-0">
                <div className="text-xs text-gray-600 mb-1">{t.pedido.destino === "oficial" ? "Corrida oficial" : "Calibración"} desde el paso {String(t.pedido.desde)} · {(t.pedido.preparados as string[]).length} preparado(s)</div>
                <Progreso tarea={t} />
              </li>
            ))}
          </ul>
        )}
      </Tarjeta>
    </div>
  );
}
