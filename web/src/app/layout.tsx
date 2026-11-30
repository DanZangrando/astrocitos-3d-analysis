import type { Metadata } from "next";
import { Inter, Montserrat } from "next/font/google";
import "./globals.css";
import { Barra } from "@/components/Barra";
import { ErrorGlobal } from "@/components/ErrorGlobal";
import { Proveedor } from "@/lib/contexto";

const inter = Inter({ subsets: ["latin"], variable: "--font-inter" });
const montserrat = Montserrat({ subsets: ["latin"], variable: "--font-montserrat" });

export const metadata: Metadata = {
  title: "Astrocitos GFAP+ · hipoxia y control",
  description: "Segmentación de astrocitos GFAP+ en confocal, esqueleto y Sholl 2D, y comparación descriptiva entre hipoxia y control.",
  icons: { icon: "/images/favicon.png" },
};

export default function RootLayout({ children }: { children: React.ReactNode }) {
  return (
    <html lang="es" className={`${inter.variable} ${montserrat.variable}`}>
      <body className="min-h-screen flex flex-col font-sans overflow-x-hidden">
        <Proveedor>
          <Barra />
          <main className="flex-1 w-full max-w-7xl mx-auto px-4 sm:px-6 lg:px-8 py-6">
            <ErrorGlobal />
            {children}
          </main>
          <footer className="border-t border-gray-200 text-xs text-gray-500 py-4 px-4 text-center">
            Departamento de Histología y Embriología · Facultad de Medicina · Universidad de la República
          </footer>
        </Proveedor>
      </body>
    </html>
  );
}
