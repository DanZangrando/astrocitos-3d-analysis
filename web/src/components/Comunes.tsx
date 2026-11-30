"use client";

import { AlertTriangle, Box, CheckCircle2, CircleHelp, Loader2, XCircle } from "lucide-react";
import { useState } from "react";
import { enviar, prep } from "@/lib/api";
import { useDatos } from "@/lib/contexto";

export function Titulo({ children, sub }: { children: React.ReactNode; sub?: React.ReactNode }) {
  return (
    <div className="mb-5">
      <h1 className="text-2xl font-bold tracking-tight titulo">{children}</h1>
      {sub && <div className="text-gray-600 mt-1 max-w-3xl">{sub}</div>}
    </div>
  );
}

const ESTILO = {
  aviso: { c: "bg-amber-50 border-amber-300 text-amber-950", I: AlertTriangle },
  mal: { c: "bg-red-50 border-red-300 text-red-950", I: XCircle },
  bien: { c: "bg-emerald-50 border-emerald-300 text-emerald-950", I: CheckCircle2 },
  nota: { c: "bg-gray-50 border-gray-300 text-gray-800", I: CircleHelp },
};

export function Aviso({ tipo = "aviso", children }: { tipo?: keyof typeof ESTILO; children: React.ReactNode }) {
  const { c, I } = ESTILO[tipo];
  return (
    <div className={`border rounded-lg p-3 text-sm flex gap-2.5 ${c}`}>
      <I size={18} className="shrink-0 mt-0.5" aria-hidden />
      <div className="min-w-0">{children}</div>
    </div>
  );
}

export function Tarjeta({ titulo, children, className = "", extra }: { titulo?: React.ReactNode; children: React.ReactNode; className?: string; extra?: React.ReactNode }) {
  return (
    <section className={`border border-gray-200 rounded-xl shadow-sm hover:shadow-md transition-shadow p-4 bg-white min-w-0 ${className}`}>
      {(titulo || extra) && (
        <div className="flex flex-wrap items-center justify-between gap-2 mb-3">
          {titulo && <h2 className="font-semibold titulo text-[0.95rem]">{titulo}</h2>}
          {extra}
        </div>
      )}
      {children}
    </section>
  );
}

export function Cargando({ error }: { error?: string | null }) {
  return error ? <Aviso tipo="mal">{error}</Aviso> : <p className="text-sm text-gray-500 py-6">Cargando…</p>;
}

export function Sello({ ok, si = "hecho", no = "falta" }: { ok: boolean; si?: string; no?: string }) {
  return (
    <span className={`inline-flex items-center gap-1 text-xs font-medium ${ok ? "text-emerald-800" : "text-gray-500"}`}>
      {ok ? <CheckCircle2 size={14} aria-hidden /> : <XCircle size={14} aria-hidden />}
      {ok ? si : no}
    </span>
  );
}

export function Cifra({ n, etiqueta, ayuda }: { n: React.ReactNode; etiqueta: string; ayuda?: string }) {
  return (
    <div className="border border-gray-200 rounded-lg px-3 py-2 bg-white" title={ayuda}>
      <div className="text-xs text-gray-600">{etiqueta}</div>
      <div className="text-xl font-semibold cifras">{n}</div>
    </div>
  );
}

export function Grupo({ grupo }: { grupo: string }) {
  const { salud } = useDatos();
  const g = salud?.grupos[grupo];
  return (
    <span className="inline-flex items-center gap-1.5 text-xs font-semibold rounded-full px-2 py-0.5 text-white" style={{ background: g?.color ?? "#6b7280" }}>
      {g?.nombre ?? grupo}
    </span>
  );
}

/** Napari abre el volumen en esta PC, con la escala de los parámetros oficiales. */
export function BotonNapari({ stem, modo = "3d", fuente = "oficial" }: { stem: string; modo?: "3d" | "2d"; fuente?: string }) {
  const { salud } = useDatos();
  const [estado, setEstado] = useState<"quieto" | "abriendo" | "abierto">("quieto");
  const [error, setError] = useState<string | null>(null);
  if (salud && !salud.napari) return <span className="text-xs text-gray-500">Napari no está instalado (extra <code>visor</code>).</span>;
  const abrir = async () => {
    setEstado("abriendo");
    setError(null);
    try {
      await enviar(`${prep(stem)}/napari`, { modo, fuente });
      setEstado("abierto");
      setTimeout(() => setEstado("quieto"), 6000);
    } catch (e) {
      setEstado("quieto");
      setError(e instanceof Error ? e.message : String(e));
    }
  };
  return (
    <span className="inline-flex flex-col items-start gap-1">
      <button onClick={abrir} disabled={estado === "abriendo"} className="inline-flex items-center gap-1.5 rounded-md border border-catedra text-catedra hover:bg-catedra hover:text-white transition-colors disabled:opacity-60 text-sm px-3 py-1.5 font-medium">
        {estado === "abriendo" ? <Loader2 size={14} className="animate-spin" aria-hidden /> : <Box size={14} aria-hidden />}
        {estado === "abriendo" ? "Abriendo…" : estado === "abierto" ? "Abierto en Napari" : `Abrir en Napari (${modo.toUpperCase()})`}
      </button>
      {error && <span className="text-xs text-red-800">{error}</span>}
    </span>
  );
}

export function Boton({ children, onClick, disabled, secundario = false, type = "button" }: { children: React.ReactNode; onClick?: () => void; disabled?: boolean; secundario?: boolean; type?: "button" | "submit" }) {
  return (
    <button type={type} onClick={onClick} disabled={disabled}
      className={`inline-flex items-center gap-1.5 rounded-md text-sm px-3 py-1.5 font-medium transition-colors disabled:opacity-50 disabled:cursor-not-allowed ${secundario ? "border border-gray-300 text-gray-800 hover:bg-gray-50" : "bg-catedra text-white hover:bg-catedra-oscuro"}`}>
      {children}
    </button>
  );
}

/** Tabla densa con cifras alineadas. Desborda hacia el costado dentro de su caja, nunca la página. */
export function Tabla({ filas, columnas, max = 400 }: { filas: Record<string, unknown>[]; columnas: { k: string; n: string; d?: number }[]; max?: number }) {
  if (!filas.length) return <p className="text-sm text-gray-500">Sin filas.</p>;
  return (
    <div className="overflow-auto border border-gray-200 rounded-lg" style={{ maxHeight: max }}>
      <table className="text-sm cifras w-full">
        <thead className="bg-gray-50 sticky top-0">
          <tr>{columnas.map((c) => <th key={c.k} className="text-left font-semibold px-2 py-1.5 whitespace-nowrap border-b border-gray-200">{c.n}</th>)}</tr>
        </thead>
        <tbody>
          {filas.map((f, i) => (
            <tr key={i} className="odd:bg-white even:bg-gray-50/60">
              {columnas.map((c) => {
                const v = f[c.k];
                return <td key={c.k} className={`px-2 py-1 whitespace-nowrap ${typeof v === "number" ? "text-right" : ""}`}>{typeof v === "number" ? v.toLocaleString("es-UY", { maximumFractionDigits: c.d ?? 2 }) : v === null || v === undefined ? "—" : String(v)}</td>;
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
