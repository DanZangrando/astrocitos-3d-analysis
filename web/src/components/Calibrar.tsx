"use client";

import { Loader2, Play, Save } from "lucide-react";
import { useCallback, useEffect, useState } from "react";
import { enviar, fecha, pedir, type Paso, type Tarea, type Valor } from "@/lib/api";
import { useDatos } from "@/lib/contexto";
import { Aviso, Boton, Tarjeta } from "./Comunes";

const fmtValor = (v: unknown) => (typeof v === "boolean" ? (v ? "sí" : "no") : v === undefined || v === null ? "—" : String(v).replace(".", ","));

/** Controles generados del esquema de un paso: etiqueta, unidad, rango y ayuda vienen de la API. */
export function Parametros({ paso, valores, cambiar }: { paso: Paso; valores: Record<string, Valor>; cambiar: (k: string, v: Valor) => void }) {
  const { pasos } = useDatos();
  const oficiales = pasos?.oficiales ?? {};
  if (!paso.parametros.length) return <p className="text-sm text-gray-500">Este paso no tiene parámetros.</p>;
  return (
    <div className="grid sm:grid-cols-2 gap-x-4 gap-y-3">
      {paso.parametros.map((p) => {
        const oficial = oficiales[p.clave] as Valor | undefined;
        const v = valores[p.clave] ?? oficial ?? p.defecto_codigo;
        const cambiado = valores[p.clave] !== undefined && valores[p.clave] !== oficial;
        const id = `p-${p.clave}`;
        return (
          <div key={p.clave} className={`rounded-lg p-2 -m-0.5 ${cambiado ? "bg-amber-50 ring-1 ring-amber-300" : ""}`}>
            <label htmlFor={id} className="text-sm font-medium text-gray-800 flex items-baseline justify-between gap-2">
              <span>{p.etiqueta}{p.unidad && <span className="font-normal text-gray-500"> ({p.unidad})</span>}</span>
              <span className="text-xs font-normal text-gray-500 cifras whitespace-nowrap">oficial {fmtValor(oficial)}</span>
            </label>
            {p.tipo === "booleano" ? (
              <label className="mt-1 inline-flex items-center gap-2 text-sm">
                <input id={id} type="checkbox" checked={Boolean(v)} onChange={(e) => cambiar(p.clave, e.target.checked)} /> {Boolean(v) ? "Sí" : "No"}
              </label>
            ) : p.tipo === "opcion" ? (
              <select id={id} value={String(v)} onChange={(e) => cambiar(p.clave, e.target.value)} className="mt-1 w-full border border-gray-300 rounded-md px-2 py-1 bg-white text-sm">
                {p.opciones.map((o) => <option key={o}>{o}</option>)}
              </select>
            ) : (
              <input id={id} type="number" value={Number(v)} min={p.minimo ?? undefined} max={p.maximo ?? undefined} step={p.paso ?? "any"}
                onChange={(e) => e.target.value !== "" && cambiar(p.clave, p.tipo === "entero" ? Math.round(Number(e.target.value)) : Number(e.target.value))}
                className="mt-1 w-full border border-gray-300 rounded-md px-2 py-1 text-sm cifras" />
            )}
            <p className="text-xs text-gray-600 mt-1">{p.ayuda}{(p.minimo !== null || p.maximo !== null) && <span className="text-gray-400"> Rango {p.minimo ?? "—"} a {p.maximo ?? "—"}.</span>}</p>
          </div>
        );
      })}
    </div>
  );
}

const CLAVE = (pagina: string, stem: string) => `tarea:${pagina}:${stem}`;

/** Sigue una tarea en disco: el id se guarda en el navegador, así la página recupera el avance al recargar. */
export function useTarea(pagina: string, stem: string | null) {
  const [tarea, setTarea] = useState<Tarea | null>(null);
  const [id, setId] = useState<string | null>(null);
  useEffect(() => {
    setTarea(null);
    if (!stem) return setId(null);
    try { setId(localStorage.getItem(CLAVE(pagina, stem))); } catch { setId(null); }
  }, [pagina, stem]);
  useEffect(() => {
    if (!id) return;
    let vivo = true;
    let reloj: ReturnType<typeof setTimeout>;
    const mirar = () =>
      pedir<Tarea>(`/api/tareas/${id}`)
        .then((t) => { if (!vivo) return; setTarea(t); if (t.estado === "en_cola" || t.estado === "corriendo") reloj = setTimeout(mirar, 1500); })
        .catch(() => { if (vivo) { setTarea(null); setId(null); } });
    mirar();
    return () => { vivo = false; clearTimeout(reloj); };
  }, [id]);
  const fijar = useCallback((t: Tarea) => {
    if (stem) try { localStorage.setItem(CLAVE(pagina, stem), t.id); } catch {}
    setTarea(t);
    setId(t.id);
  }, [pagina, stem]);
  const olvidar = useCallback(() => {
    if (stem) try { localStorage.removeItem(CLAVE(pagina, stem)); } catch {}
    setTarea(null);
    setId(null);
  }, [pagina, stem]);
  return { tarea, fijar, olvidar };
}

export function Progreso({ tarea }: { tarea: Tarea }) {
  const corriendo = tarea.estado === "en_cola" || tarea.estado === "corriendo";
  const pct = tarea.total ? Math.round((100 * tarea.hecho) / tarea.total) : 0;
  const color = tarea.estado === "lista" ? "bg-emerald-600" : tarea.estado === "error" || tarea.estado === "interrumpida" ? "bg-red-600" : "bg-catedra";
  const nombre = { en_cola: "En cola", corriendo: "Corriendo", lista: "Terminada", error: "Con error", interrumpida: "Interrumpida" }[tarea.estado] ?? tarea.estado;
  return (
    <div className="text-sm space-y-1.5" aria-live="polite">
      <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
        {corriendo && <Loader2 size={14} className="animate-spin text-catedra" aria-hidden />}
        <strong>{nombre}</strong>
        <span className="text-gray-600">{tarea.etapa}</span>
        <span className="text-gray-500 text-xs cifras">{tarea.hecho}/{tarea.total} preparados · tarea <code>{tarea.id}</code> · {fecha(tarea.creada)}</span>
      </div>
      <div className="h-2 bg-gray-100 rounded-full overflow-hidden" role="progressbar" aria-valuenow={pct} aria-valuemin={0} aria-valuemax={100}>
        <div className={`h-full ${color} transition-all ${corriendo && !pct ? "animate-pulse w-1/12" : ""}`} style={pct ? { width: `${pct}%` } : undefined} />
      </div>
      {tarea.actual && <p className="text-xs text-gray-600">Ahora: {tarea.actual}</p>}
      {tarea.error && <Aviso tipo="mal">{tarea.error}</Aviso>}
      {!tarea.error && tarea.errores?.map((e) => <Aviso key={e.preparado} tipo="mal"><strong>{e.preparado}:</strong> {e.error}</Aviso>)}
    </div>
  );
}

/**
 * Calibrar un paso sobre el preparado elegido: corre en otro proceso, escribe en data/calibracion/<tarea>/ y nunca en
 * data/processed. Al terminar, ``onLista`` recibe el id para mirar ese resultado. Guardar como oficiales es aparte.
 */
export function PanelCalibrar({ pagina, stem, pasos, desde, valores, setValores, onLista }: {
  pagina: string; stem: string; pasos: Paso[]; desde: "01" | "02" | "03" | "04"; valores: Record<string, Valor>;
  setValores: (v: Record<string, Valor>) => void; onLista: (id: string | null) => void;
}) {
  const { salud, pasos: esquema, recargar } = useDatos();
  const { tarea, fijar, olvidar } = useTarea(pagina, stem);
  const [error, setError] = useState<string | null>(null);
  const [guardado, setGuardado] = useState<string | null>(null);
  const [enviando, setEnviando] = useState(false);
  const oficiales = esquema?.oficiales ?? {};
  const cambios = Object.fromEntries(Object.entries(valores).filter(([k, v]) => v !== oficiales[k]));
  const nCambios = Object.keys(cambios).length;
  const corriendo = tarea?.estado === "en_cola" || tarea?.estado === "corriendo";
  const sinCellpose = pasos.some((p) => p.necesita_cellpose) && salud && !salud.cellpose;
  const listaId = tarea?.estado === "lista" ? tarea.id : null;
  useEffect(() => onLista(listaId), [listaId, onLista]);

  const correr = async () => {
    setError(null);
    setEnviando(true);
    try {
      fijar(await enviar<Tarea>("/api/tareas", { destino: "calibracion", desde, preparados: [stem], parametros: cambios }));
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setEnviando(false);
    }
  };
  const guardar = async () => {
    if (!window.confirm(`Guardar ${nCambios} cambio(s) en los parámetros oficiales (${esquema?.archivo})? La corrida oficial no se recalcula sola: hay que lanzarla desde la página Corrida.`)) return;
    setError(null);
    try {
      await enviar("/api/parametros/oficiales", { parametros: cambios }, "PUT");
      setGuardado(`Guardado en ${esquema?.archivo}.`);
      setValores({});
      recargar();
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    }
  };
  return (
    <Tarjeta titulo="Calibrar en este preparado">
      <div className="space-y-4">
        {pasos.map((p) => (
          <div key={p.clave}>
            <h3 className="text-sm font-semibold text-catedra mb-2">{p.numero} · {p.titulo}</h3>
            <Parametros paso={p} valores={valores} cambiar={(k, v) => setValores({ ...valores, [k]: v })} />
          </div>
        ))}
        {sinCellpose && <Aviso tipo="aviso">Cellpose no está instalado en este entorno: este paso no se puede correr acá. Se pueden mirar los resultados oficiales.</Aviso>}
        <div className="flex flex-wrap items-center gap-2">
          <Boton onClick={correr} disabled={corriendo || enviando || Boolean(sinCellpose)}><Play size={14} aria-hidden />Calibrar desde el paso {desde}</Boton>
          <Boton secundario onClick={() => setValores({})} disabled={!nCambios}>Volver a los oficiales</Boton>
          <Boton secundario onClick={guardar} disabled={!nCambios || corriendo}><Save size={14} aria-hidden />Guardar como oficiales</Boton>
          <span className="text-xs text-gray-600">{nCambios ? `${nCambios} cambio(s) respecto de los oficiales` : "Con los parámetros oficiales"}</span>
        </div>
        <p className="text-xs text-gray-600">La calibración corre en segundo plano y escribe en <code>data/calibracion/&lt;tarea&gt;/</code>: no pisa la corrida oficial de <code>data/processed</code>. Para pasos posteriores al 01 usa como entrada las salidas oficiales.</p>
        {error && <Aviso tipo="mal">{error}</Aviso>}
        {guardado && <Aviso tipo="bien">{guardado}</Aviso>}
        {tarea && (
          <div className="border-t border-gray-100 pt-3">
            <Progreso tarea={tarea} />
            {!corriendo && <button className="text-xs underline text-gray-600 mt-1" onClick={olvidar}>Olvidar esta calibración</button>}
          </div>
        )}
      </div>
    </Tarjeta>
  );
}

/** Elegir qué se mira: la corrida oficial o la última calibración terminada de este preparado. */
export function SelectorFuente({ fuente, setFuente, calibracion }: { fuente: string; setFuente: (f: string) => void; calibracion: string | null }) {
  return (
    <div className="inline-flex rounded-md border border-gray-300 overflow-hidden text-sm" role="group" aria-label="Qué resultado mirar">
      <button onClick={() => setFuente("oficial")} aria-pressed={fuente === "oficial"} className={`px-3 py-1 ${fuente === "oficial" ? "bg-catedra text-white" : "bg-white hover:bg-gray-50"}`}>Corrida oficial</button>
      <button onClick={() => calibracion && setFuente(calibracion)} disabled={!calibracion} aria-pressed={fuente !== "oficial"}
        className={`px-3 py-1 border-l border-gray-300 disabled:text-gray-400 ${fuente !== "oficial" ? "bg-amber-500 text-white" : "bg-white hover:bg-gray-50"}`}>
        Calibración{calibracion ? "" : " (sin correr)"}
      </button>
    </div>
  );
}
