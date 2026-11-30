"use client";

import { useEffect, useState } from "react";
import { urlVista } from "@/lib/api";
import { useDatos } from "@/lib/contexto";

type Props = { stem: string; fondo: string; capa?: string | null; z?: number | null; fuente?: string; ancho?: number; version?: number; titulo?: string };

/** Vista PNG reducida, en un visor oscuro. Al cambiar de imagen se cancela el pedido anterior: no llega tarde y pisa la nueva. */
export function Vista({ stem, fondo, capa, z, fuente = "oficial", ancho = 768, version, titulo }: Props) {
  const { salud } = useDatos();
  const [src, setSrc] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [cargando, setCargando] = useState(true);
  const url = urlVista(stem, { fondo, capa, z, fuente, ancho, v: version });
  useEffect(() => {
    const ctrl = new AbortController();
    let objeto: string | null = null;
    setCargando(true);
    setError(null);
    fetch(url, { signal: ctrl.signal })
      .then(async (r) => {
        if (!r.ok) {
          let d = r.statusText;
          try { d = (await r.json()).detail ?? d; } catch {}
          throw new Error(d);
        }
        objeto = URL.createObjectURL(await r.blob());
        setSrc(objeto);
        setCargando(false);
      })
      .catch((e) => { if (!ctrl.signal.aborted) { setError(e instanceof Error ? e.message : String(e)); setSrc(null); setCargando(false); } });
    return () => { ctrl.abort(); if (objeto) URL.revokeObjectURL(objeto); };
  }, [url]);
  const info = capa ? salud?.capas[capa] : null;
  return (
    <figure className="min-w-0">
      <div className="relative bg-gray-950 rounded-lg overflow-hidden aspect-square w-full">
        {src && !error && (
          // eslint-disable-next-line @next/next/no-img-element
          <img src={src} alt={titulo ?? `${stem}: ${salud?.fondos[fondo] ?? fondo}${info ? ` con ${info.nombre}` : ""}`} className={`w-full h-full object-contain transition-opacity ${cargando ? "opacity-50" : ""}`} />
        )}
        {cargando && <span className="absolute top-2 left-2 text-xs text-white/80 bg-black/40 rounded px-1.5 py-0.5">Cargando…</span>}
        {error && <div className="absolute inset-0 flex items-center justify-center p-4 text-center text-sm text-white/85">{error}</div>}
      </div>
      <figcaption className="mt-1.5 text-xs text-gray-600 flex flex-wrap items-center gap-x-3 gap-y-1">
        {titulo && <span className="font-medium text-gray-800">{titulo}</span>}
        <span>{salud?.fondos[fondo] ?? fondo}{z === null || z === undefined ? " · proyección máxima" : ` · plano ${z + 1}`}</span>
        {info && <span className="inline-flex items-center gap-1"><span className="inline-block w-2.5 h-2.5 rounded-sm" style={{ background: info.color }} aria-hidden />{info.nombre}</span>}
      </figcaption>
    </figure>
  );
}

/** Fondo, capa y plano. ``capas`` limita qué capas se ofrecen; ``planos`` es el número de planos Z del preparado. */
export function ControlesVista({ fondo, setFondo, capa, setCapa, z, setZ, planos, capas, disponibles }: {
  fondo: string; setFondo: (f: string) => void; capa: string | null; setCapa: (c: string | null) => void;
  z: number | null; setZ: (z: number | null) => void; planos: number; capas: string[]; disponibles?: Record<string, boolean>;
}) {
  const { salud } = useDatos();
  if (!salud) return null;
  const capaInfo = capa ? salud.capas[capa] : null;
  return (
    <div className="flex flex-wrap items-end gap-3 text-sm">
      <label className="flex flex-col gap-1">
        <span className="text-gray-700 font-medium">Fondo</span>
        <select value={fondo} onChange={(e) => setFondo(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1 bg-white">
          {Object.entries(salud.fondos).map(([k, n]) => <option key={k} value={k}>{n}</option>)}
        </select>
      </label>
      <label className="flex flex-col gap-1">
        <span className="text-gray-700 font-medium">Máscara</span>
        <select value={capa ?? ""} onChange={(e) => setCapa(e.target.value || null)} className="border border-gray-300 rounded-md px-2 py-1 bg-white">
          <option value="">Ninguna</option>
          {capas.map((k) => <option key={k} value={k} disabled={disponibles ? !disponibles[k] : false}>{salud.capas[k].nombre}{disponibles && !disponibles[k] ? " (falta)" : ""}</option>)}
        </select>
      </label>
      <div className="flex flex-col gap-1 min-w-[12rem]">
        <span className="text-gray-700 font-medium">Plano Z {capaInfo?.dims === 2 || fondo === "gfap_2d" ? <span className="font-normal text-gray-500">(la capa es 2D)</span> : null}</span>
        <div className="flex items-center gap-2">
          <label className="inline-flex items-center gap-1 text-xs whitespace-nowrap">
            <input type="checkbox" checked={z === null} onChange={(e) => setZ(e.target.checked ? null : Math.floor(planos / 2))} />
            Proyección máxima
          </label>
          {z !== null && (
            <>
              <input type="range" min={0} max={Math.max(planos - 1, 0)} value={z} onChange={(e) => setZ(Number(e.target.value))} aria-label="Plano Z" className="accent-[#6b2885] w-28" />
              <span className="cifras text-xs w-12">{z + 1}/{planos}</span>
            </>
          )}
        </div>
      </div>
    </div>
  );
}
