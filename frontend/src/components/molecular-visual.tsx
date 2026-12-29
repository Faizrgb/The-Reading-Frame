export function MolecularVisual() {
  const rungs = Array.from({ length: 8 }, (_, index) => ({
    y: 104 + index * 43,
    left: 72 + (index % 2 === 0 ? 4 : 24),
    right: 216 - (index % 2 === 0 ? 4 : 24),
  }));

  return (
    <div className="molecular-scene" aria-hidden="true">
      <svg viewBox="0 0 620 620" role="presentation" className="h-full w-full">
        <defs>
          <linearGradient id="helix-a" x1="0" y1="0" x2="1" y2="1">
            <stop offset="0" stopColor="var(--molecule-blue)" />
            <stop offset="1" stopColor="var(--molecule-lilac)" />
          </linearGradient>
          <filter id="soft-depth" x="-40%" y="-40%" width="180%" height="180%">
            <feGaussianBlur stdDeviation="8" />
          </filter>
        </defs>

        <g className="helix-group" transform="translate(34 58) rotate(-8 150 230)">
          <path d="M90 28 C260 118 36 198 210 284 C354 354 102 430 230 510" fill="none" stroke="url(#helix-a)" strokeWidth="5" strokeLinecap="round" />
          <path d="M220 28 C54 118 274 198 102 284 C-42 354 210 430 82 510" fill="none" stroke="var(--molecule-ink)" strokeOpacity=".48" strokeWidth="4" strokeLinecap="round" />
          {rungs.map((rung, index) => (
            <g key={rung.y} className="helix-rung" style={{ animationDelay: `${index * -0.35}s` }}>
              <line x1={rung.left} y1={rung.y} x2={rung.right} y2={rung.y} stroke="var(--molecule-line)" strokeWidth="2" />
              <circle cx={rung.left} cy={rung.y} r="5" fill="var(--molecule-blue)" />
              <circle cx={rung.right} cy={rung.y} r="5" fill="var(--molecule-lilac)" />
            </g>
          ))}
        </g>

        <g className="protein-group" transform="translate(300 125)">
          <path d="M42 137 C23 77 84 35 140 67 C181 91 186 30 244 48 C305 67 293 131 255 158 C215 186 283 214 251 269 C218 326 158 289 125 266 C90 242 65 310 22 275 C-20 240 28 198 42 137Z" fill="var(--protein-fill)" stroke="var(--molecule-line)" strokeWidth="2" />
          <path d="M62 145 C76 87 143 129 166 88 C185 55 244 88 225 133 C207 174 151 147 136 192 C122 234 73 213 62 177" fill="none" stroke="url(#helix-a)" strokeWidth="8" strokeLinecap="round" strokeLinejoin="round" />
          <path d="M84 247 C119 209 151 263 187 233 C214 210 245 232 235 264" fill="none" stroke="var(--molecule-ink)" strokeOpacity=".44" strokeWidth="5" strokeLinecap="round" />
          {[ [62,145], [102,114], [166,88], [225,133], [136,192], [84,247], [187,233], [235,264] ].map(([cx, cy], index) => (
            <circle key={`${cx}-${cy}`} cx={cx} cy={cy} r={index % 3 === 0 ? 7 : 5} fill={index % 2 === 0 ? "var(--molecule-blue)" : "var(--molecule-lilac)"} />
          ))}
        </g>

        <path className="information-path" d="M255 324 C310 280 337 251 374 232" fill="none" stroke="var(--molecule-blue)" strokeWidth="2" strokeDasharray="5 12" strokeLinecap="round" />
        <circle className="information-pulse" cx="310" cy="280" r="7" fill="var(--molecule-blue)" filter="url(#soft-depth)" />
        <text x="74" y="562" className="molecular-label">SEQUENCE</text>
        <text x="420" y="510" className="molecular-label">STRUCTURE</text>
      </svg>
    </div>
  );
}