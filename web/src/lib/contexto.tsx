"use client";

import { createContext, useCallback, useContext, useEffect, useState } from "react";
import { pedir, type Pasos, type PreparadoResumen, type Salud } from "./api";

type Datos = { salud: Salud | null; pasos: Pasos | null; preparados: PreparadoResumen[]; error: string | null; recargar: () => void };

const Contexto = createContext<Datos>({ salud: null, pasos: null, preparados: [], error: null, recargar: () => {} });

/** Lo que usan todas las páginas se pide una vez. Si falla, el layout lo dice una sola vez. */
export function Proveedor({ children }: { children: React.ReactNode }) {
  const [salud, setSalud] = useState<Salud | null>(null);
  const [pasos, setPasos] = useState<Pasos | null>(null);
  const [preparados, setPreparados] = useState<PreparadoResumen[]>([]);
  const [error, setError] = useState<string | null>(null);
  const recargar = useCallback(() => {
    Promise.all([pedir<Salud>("/api/salud"), pedir<Pasos>("/api/pasos"), pedir<PreparadoResumen[]>("/api/preparados")])
      .then(([s, p, l]) => { setSalud(s); setPasos(p); setPreparados(l); setError(null); })
      .catch((e) => setError(e instanceof Error ? e.message : String(e)));
  }, []);
  useEffect(recargar, [recargar]);
  return <Contexto.Provider value={{ salud, pasos, preparados, error, recargar }}>{children}</Contexto.Provider>;
}

export const useDatos = () => useContext(Contexto);

/** El preparado elegido vive en la URL (?p=), así una vista se puede compartir y sobrevive a recargar. */
export function usePreparado(): [string | null, (stem: string) => void] {
  const { preparados } = useDatos();
  const [stem, setStem] = useState<string | null>(null);
  useEffect(() => {
    if (!preparados.length) return;
    const pedido = new URLSearchParams(window.location.search).get("p");
    let guardado: string | null = null;
    try { guardado = localStorage.getItem("preparado"); } catch {}
    const valido = (s: string | null) => (s && preparados.some((p) => p.stem === s) ? s : null);
    setStem(valido(pedido) ?? valido(guardado) ?? preparados[0].stem);
  }, [preparados]);
  const elegir = useCallback((s: string) => {
    setStem(s);
    const u = new URL(window.location.href);
    u.searchParams.set("p", s);
    window.history.replaceState(null, "", u.toString());
    try { localStorage.setItem("preparado", s); } catch {}
  }, []);
  return [stem, elegir];
}
