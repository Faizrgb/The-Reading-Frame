import { Link } from "@tanstack/react-router";
import { Menu, X } from "lucide-react";
import { useCallback, useEffect, useMemo, useState } from "react";

import { Button } from "@/components/ui/button";
import { useScrollSpy } from "@/hooks/use-reveal";

const navItems = [
  { label: "Tools", id: "tools" },
  { label: "Objectives", id: "objectives" },
  { label: "Difference", id: "difference" },
  { label: "Future", id: "future" },
];

export function SiteHeader() {
  const [menuOpen, setMenuOpen] = useState(false);
  const [activeId, setActiveId] = useState<string | null>(null);
  const [progress, setProgress] = useState(0);

  const ids = useMemo(() => navItems.map((item) => item.id), []);
  const handleActive = useCallback((id: string | null) => setActiveId(id), []);
  useScrollSpy(ids, handleActive);

  useEffect(() => {
    const onScroll = () => {
      const max = document.documentElement.scrollHeight - window.innerHeight;
      setProgress(max > 0 ? Math.min(1, window.scrollY / max) : 0);
    };
    onScroll();
    window.addEventListener("scroll", onScroll, { passive: true });
    return () => window.removeEventListener("scroll", onScroll);
  }, []);

  return (
    <header className="fixed inset-x-0 top-0 z-50 px-4 pt-4 sm:px-6">
      <div className="mx-auto max-w-[1440px]">
        <div className="relative grid grid-cols-[minmax(0,1fr)_auto] items-center gap-4 overflow-hidden rounded-[1.35rem] border border-border/80 bg-background/80 px-4 py-3 shadow-nav backdrop-blur-xl sm:px-5 lg:grid-cols-[minmax(0,1fr)_auto_minmax(0,1fr)]">
          <span className="nav-progress" style={{ transform: `scaleX(${progress})` }} aria-hidden="true" />
          <Link to="/" className="min-w-0 font-display text-sm font-bold uppercase tracking-[0.12em] text-foreground focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring">
            <span className="block truncate">The Reading Frame</span>
          </Link>

          <nav aria-label="Primary navigation" className="hidden items-center gap-7 lg:flex">
            {navItems.map((item) => (
              <a
                key={item.label}
                href={`/#${item.id}`}
                className="nav-link"
                data-active={activeId === item.id ? "true" : undefined}
                aria-current={activeId === item.id ? "true" : undefined}
              >
                {item.label}
              </a>
            ))}
          </nav>

          <div className="hidden justify-self-end lg:block">
            <Button asChild variant="frame" size="sm">
              <a href="/#tools">Enter tool mode</a>
            </Button>
          </div>

          <Button
            variant="ghost"
            size="icon"
            className="justify-self-end lg:hidden"
            aria-label={menuOpen ? "Close menu" : "Open menu"}
            aria-expanded={menuOpen}
            onClick={() => setMenuOpen((open) => !open)}
          >
            {menuOpen ? <X aria-hidden="true" /> : <Menu aria-hidden="true" />}
          </Button>
        </div>

        {menuOpen ? (
          <nav aria-label="Mobile navigation" className="mt-2 rounded-[1.35rem] border border-border/80 bg-background/95 p-3 shadow-nav backdrop-blur-xl lg:hidden">
            <div className="grid gap-1">
              {navItems.map((item) => (
                <a key={item.label} href={`/#${item.id}`} className="mobile-nav-link" onClick={() => setMenuOpen(false)}>
                  {item.label}
                </a>
              ))}
              <Button asChild variant="frame" className="mt-2 w-full">
                <a href="/#tools" onClick={() => setMenuOpen(false)}>Enter tool mode</a>
              </Button>
            </div>
          </nav>
        ) : null}
      </div>
    </header>
  );
}
