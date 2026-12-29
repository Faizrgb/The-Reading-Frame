type ToolGlyphProps = {
  kind: "sequence" | "translation" | "protein" | "amr";
};

export function ToolGlyph({ kind }: ToolGlyphProps) {
  if (kind === "sequence") {
    return <svg viewBox="0 0 180 100" aria-hidden="true" className="tool-glyph"><path d="M12 22 C48 6 60 45 94 25 S142 9 168 24"/><path d="M12 76 C48 92 60 53 94 73 S142 89 168 74"/><path d="M31 18V80M68 25V73M106 23V75M144 17V81"/></svg>;
  }
  if (kind === "translation") {
    return <svg viewBox="0 0 180 100" aria-hidden="true" className="tool-glyph"><path d="M13 30H102"/><path d="m93 21 11 9-11 9"/><path d="M20 58h24v24H20zM59 58h24v24H59zM98 58h24v24H98z"/><circle cx="151" cy="70" r="15"/></svg>;
  }
  if (kind === "protein") {
    return <svg viewBox="0 0 180 100" aria-hidden="true" className="tool-glyph"><path d="M20 60 C36 14 65 78 83 35 C103 -8 118 86 159 42"/><circle cx="20" cy="60" r="6"/><circle cx="83" cy="35" r="6"/><circle cx="159" cy="42" r="6"/><path d="M48 25c8 6 8 16 0 22M123 53c9 7 9 18 0 25"/></svg>;
  }
  return <svg viewBox="0 0 180 100" aria-hidden="true" className="tool-glyph"><path d="M90 12 143 31v29c0 26-25 36-53 42-28-6-53-16-53-42V31z"/><path d="M62 55h56M73 39l34 32M107 39 73 71"/><circle cx="90" cy="55" r="27"/></svg>;
}