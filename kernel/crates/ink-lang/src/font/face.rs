use read_fonts::model::glyph::outline::PathSink;
use read_fonts::tables::gdef::Gdef;
use read_fonts::tables::variations::{DeltaSetIndex, ItemVariationStore};
use read_fonts::types::{F2Dot14, GlyphId, Tag};
use read_fonts::{FontData, FontRead, FontRef};
use skrifa::MetadataProvider;
use skrifa::instance::{LocationRef, Size};
use skrifa::outline::DrawSettings;
use skrifa::outline::pen::PathStyle;

pub(crate) struct Face<'a> {
    pub font: &'a harfrust::Font,
    raw: FontRef<'a>,
}

pub(crate) trait Pen {
    fn move_to(&mut self, x: f32, y: f32);
    fn line_to(&mut self, x: f32, y: f32);
    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32);
    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32);
    fn close(&mut self);
}

struct Sink<'p>(&'p mut dyn Pen);

impl PathSink for Sink<'_> {
    fn move_to(&mut self, x: f32, y: f32) {
        self.0.move_to(x, y);
    }
    fn line_to(&mut self, x: f32, y: f32) {
        self.0.line_to(x, y);
    }
    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        self.0.quad_to(x1, y1, x, y);
    }
    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        self.0.curve_to(x1, y1, x2, y2, x, y);
    }
    fn close(&mut self) {
        self.0.close();
    }
}

impl<'a> Face<'a> {
    pub fn new(bytes: &'a [u8], font: &'a harfrust::Font) -> Result<Face<'a>, String> {
        let raw = FontRef::new(bytes).map_err(|e| format!("not a font ink reads: {e}"))?;
        Ok(Face { font, raw })
    }

    pub fn units_per_em(&self) -> u16 {
        self.font.units_per_em()
    }

    pub fn number_of_glyphs(&self) -> u16 {
        self.font.num_glyphs().min(u16::MAX as u32) as u16
    }

    pub fn glyph_index(&self, c: char) -> Option<u16> {
        self.font.charmap().map_unicode(c as u32).map(|g| g.to_u32() as u16)
    }

    pub fn outline_glyph(&self, g: u16, pen: &mut dyn Pen) {
        if let Some(o) = self.raw.outline_glyphs().get(GlyphId::new(g as u32)) {
            let settings = DrawSettings::unhinted(Size::unscaled(), LocationRef::new(self.coords())).with_path_style(PathStyle::HarfBuzz);
            let _ = o.draw(settings, &mut Sink(pen));
        }
    }

    pub fn advance(&self, g: u16) -> f64 {
        self.font.glyph_metrics().h_advance_exact(GlyphId::new(g as u32)).to_f64()
    }

    pub fn coords(&self) -> &[F2Dot14] {
        self.font.normalized_coords()
    }

    pub fn table(&self, tag: &[u8; 4]) -> Option<&'a [u8]> {
        self.raw.table_data(Tag::new(tag)).map(|d| d.as_bytes())
    }

    pub fn var_store(&self) -> Result<Option<ItemVariationStore<'a>>, String> {
        let Some(t) = self.table(b"GDEF") else { return Ok(None) };
        let gdef = Gdef::read(FontData::new(t)).map_err(|e| format!("its GDEF table cannot be read: {e}"))?;
        gdef.item_var_store().transpose().map_err(|e| format!("its GDEF variation store cannot be read: {e}"))
    }

    pub fn delta(store: &ItemVariationStore, coords: &[F2Dot14], outer: u16, inner: u16) -> f64 {
        store.compute_delta(DeltaSetIndex { outer, inner }, coords).map_or(0.0, |d| d.to_f64())
    }
}
