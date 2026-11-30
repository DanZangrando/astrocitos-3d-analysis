"use client";

import { useDatos } from "@/lib/contexto";
import { Aviso } from "./Comunes";

/** Si falla la carga inicial, se dice una vez acá y no en cada página. */
export function ErrorGlobal() {
  const { error, recargar } = useDatos();
  if (!error) return null;
  return (
    <div className="mb-4">
      <Aviso tipo="mal">
        <strong>No se pudo leer la API.</strong> {error}{" "}
        <button className="underline" onClick={recargar}>Reintentar</button>
      </Aviso>
    </div>
  );
}
