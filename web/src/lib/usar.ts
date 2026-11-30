"use client";

import { useEffect, useState } from "react";

/** Pide JSON y cancela el pedido anterior si la URL cambia, para que una respuesta vieja no pise la nueva. */
export function useJSON<T>(url: string | null, version = 0): { datos: T | null; error: string | null; cargando: boolean } {
  const [estado, setEstado] = useState<{ datos: T | null; error: string | null; cargando: boolean }>({ datos: null, error: null, cargando: Boolean(url) });
  useEffect(() => {
    if (!url) return setEstado({ datos: null, error: null, cargando: false });
    const ctrl = new AbortController();
    setEstado((e) => ({ ...e, cargando: true, error: null }));
    fetch(url, { signal: ctrl.signal })
      .then(async (r) => {
        if (!r.ok) {
          let d = r.statusText;
          try { d = (await r.json()).detail ?? d; } catch {}
          throw new Error(d);
        }
        return r.json();
      })
      .then((datos: T) => setEstado({ datos, error: null, cargando: false }))
      .catch((e) => { if (!ctrl.signal.aborted) setEstado({ datos: null, error: e instanceof Error ? e.message : String(e), cargando: false }); });
    return () => ctrl.abort();
  }, [url, version]);
  return estado;
}
