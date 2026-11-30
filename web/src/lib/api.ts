import type { components } from "./api-tipos";

/** Tipos generados del OpenAPI de FastAPI (`npm run tipos`), no escritos a mano. */
export type S = components["schemas"];
export type Salud = S["Salud"];
export type Pasos = S["Pasos"];
export type Paso = S["Paso"];
export type Parametro = S["Parametro"];
export type PreparadoResumen = S["PreparadoResumen"];
export type PreparadoDetalle = S["PreparadoDetalle"];
export type Tarea = S["Tarea"];
export type Comparacion = S["Comparacion"];
export type Pipeline = S["Pipeline"];
export type Valor = number | boolean | string;
export type Fila = Record<string, number | string | boolean | null>;

export async function pedir<T>(ruta: string, init?: RequestInit): Promise<T> {
  let r: Response;
  try {
    r = await fetch(ruta, init);
  } catch {
    throw new Error(`La API no responde (${ruta.split("?")[0]}). ¿Está corriendo ./run_app.sh?`);
  }
  if (!r.ok) {
    let detalle = r.statusText;
    try {
      const j = await r.json();
      detalle = typeof j.detail === "string" ? j.detail : JSON.stringify(j.detail ?? j);
    } catch {}
    throw new Error(detalle);
  }
  return r.json();
}

export const enviar = <T,>(ruta: string, cuerpo: unknown, metodo = "POST") =>
  pedir<T>(ruta, { method: metodo, headers: { "Content-Type": "application/json" }, body: JSON.stringify(cuerpo) });

export const prep = (stem: string) => `/api/preparados/${encodeURIComponent(stem)}`;

export function urlVista(stem: string, o: { fondo: string; capa?: string | null; z?: number | null; fuente?: string; ancho?: number; v?: number }) {
  const q = new URLSearchParams({ fondo: o.fondo });
  if (o.capa) q.set("capa", o.capa);
  if (o.z !== null && o.z !== undefined) q.set("z", String(o.z));
  if (o.fuente && o.fuente !== "oficial") q.set("fuente", o.fuente);
  if (o.ancho) q.set("ancho", String(o.ancho));
  if (o.v) q.set("v", String(o.v));
  return `${prep(stem)}/vista?${q}`;
}

export const conFuente = (ruta: string, fuente: string) => (fuente === "oficial" ? ruta : `${ruta}?fuente=${encodeURIComponent(fuente)}`);

export const fmt = (v: unknown, d = 2) =>
  typeof v === "number" && Number.isFinite(v) ? v.toLocaleString("es-UY", { maximumFractionDigits: d, minimumFractionDigits: 0 }) : v === null || v === undefined ? "—" : String(v);

export const fecha = (seg: number | null | undefined) =>
  seg ? new Date(seg * 1000).toLocaleString("es-UY", { day: "numeric", month: "short", hour: "2-digit", minute: "2-digit", hourCycle: "h23" }) : "—";

export type Inferencia = S["Inferencia"];
export type MetricaInferencia = S["MetricaInferencia"];

/** Cifra con decimales fijos, coma decimal. */
export const fijo = (v: number | null | undefined, d = 2) =>
  typeof v === "number" && Number.isFinite(v) ? v.toLocaleString("es-UY", { minimumFractionDigits: d, maximumFractionDigits: d }) : "—";

/** Valor p con 3 decimales, sin estrellas ni umbrales. */
export const valorP = (p: number | null | undefined) => fijo(p, 3);

export const intervalo = (ic: (number | null)[] | null | undefined, d = 2) => (ic && ic.length === 2 ? `${fijo(ic[0], d)} a ${fijo(ic[1], d)}` : "—");
