"use client";

import Link from "next/link";
import { usePathname } from "next/navigation";
import { Menu, X } from "lucide-react";
import { useEffect, useState } from "react";

/** Mismo orden que las páginas 01–06 de Streamlit, más el pipeline y la corrida oficial. */
export const ENLACES = [
  { n: "Inicio", h: "/" },
  { n: "Pipeline", h: "/pipeline/" },
  { n: "Calibración", h: "/calibracion/" },
  { n: "Núcleos", h: "/nucleos/" },
  { n: "Filtrado", h: "/filtrado/" },
  { n: "Esqueleto y Sholl", h: "/esqueleto/" },
  { n: "Preparado", h: "/preparado/" },
  { n: "Comparación", h: "/comparacion/" },
  { n: "Células", h: "/celulas/" },
  { n: "Validación", h: "/validacion/" },
  { n: "Corrida", h: "/corrida/" },
];

export function Barra() {
  const ruta = usePathname();
  const [abierto, setAbierto] = useState(false);
  useEffect(() => setAbierto(false), [ruta]);
  const activo = (h: string) => (h === "/" ? ruta === "/" : ruta.startsWith(h));
  return (
    <header className="sticky top-0 z-50 shadow-md">
      <div className="bg-catedra/95 backdrop-blur-sm border-b border-white/15">
        <div className="max-w-7xl mx-auto px-4 sm:px-6 lg:px-8 flex items-center justify-between h-14">
          <Link href="/" className="flex items-center gap-2.5 shrink-0">
            {/* eslint-disable-next-line @next/next/no-img-element */}
            <img src="/images/logohisto.svg" alt="" className="w-8 h-8 bg-white rounded-full p-0.5" />
            <span className="font-bold text-lg text-white titulo tracking-tight">Astrocitos GFAP+</span>
          </Link>
          <nav aria-label="Secciones" className="hidden xl:flex items-center h-full">
            {ENLACES.map((e) => (
              <Link key={e.h} href={e.h} aria-current={activo(e.h) ? "page" : undefined}
                className={`h-full px-3 flex items-center text-sm border-l border-white/15 ${activo(e.h) ? "bg-white/20 text-white font-bold" : "text-white/90 hover:bg-white/10 font-medium"}`}>{e.n}</Link>
            ))}
          </nav>
          <button className="xl:hidden text-white p-2" aria-label="Menú" aria-expanded={abierto} onClick={() => setAbierto(!abierto)}>
            {abierto ? <X size={22} /> : <Menu size={22} />}
          </button>
        </div>
        {abierto && (
          <nav aria-label="Secciones" className="xl:hidden bg-catedra-oscuro entrada max-h-[calc(100vh-3.5rem)] overflow-y-auto">
            {ENLACES.map((e) => (
              <Link key={e.h} href={e.h} className={`block px-4 py-3 text-sm text-white border-t border-white/10 ${activo(e.h) ? "font-semibold bg-white/10" : ""}`}>{e.n}</Link>
            ))}
          </nav>
        )}
      </div>
    </header>
  );
}
