import { useEffect, useRef, useState } from "react";
import { Dna } from "lucide-react";

/**
 * A compact DNA mark that appears briefly at the pointer on click.
 * Disabled on touch devices and when the user prefers reduced motion.
 */
export function CursorDot() {
  const cursorRef = useRef<HTMLDivElement | null>(null);
  const [enabled, setEnabled] = useState(false);

  useEffect(() => {
    const finePointer = window.matchMedia("(pointer: fine)").matches;
    const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    if (!finePointer || reduced) return;
    setEnabled(true);

    const onMove = (event: PointerEvent) => {
      if (cursorRef.current) cursorRef.current.style.transform = `translate3d(${event.clientX}px, ${event.clientY}px, 0) translate(-50%, -50%)`;
    };

    const onDown = () => {
      cursorRef.current?.classList.remove("is-clicked");
      if (cursorRef.current) void cursorRef.current.offsetWidth;
      cursorRef.current?.classList.add("is-clicked");
      if (cursorRef.current) cursorRef.current.style.opacity = "1";
      window.setTimeout(() => {
        cursorRef.current?.classList.remove("is-clicked");
        if (cursorRef.current) cursorRef.current.style.opacity = "0";
      }, 380);
    };

    window.addEventListener("pointermove", onMove, { passive: true });
    window.addEventListener("pointerdown", onDown, { passive: true });

    return () => {
      window.removeEventListener("pointermove", onMove);
      window.removeEventListener("pointerdown", onDown);
    };
  }, []);

  if (!enabled) return null;

  return (
    <div ref={cursorRef} className="cursor-dna" aria-hidden="true">
      <Dna strokeWidth={1.8} />
    </div>
  );
}
