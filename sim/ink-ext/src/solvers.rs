use ink::lang::view::ModelView;
use ink_claims::Tool;
use std::cell::RefCell;

struct Sim<'a> {
    effort: ink_effort::Effort<'a>,
    studies: ink_study::Studies<'a>,
}

impl ink_cli::Solvers for Sim<'_> {
    fn tools(&self) -> Vec<&dyn Tool> {
        vec![&self.effort, &self.studies]
    }
    fn at(&self, moment: usize) -> Option<Box<dyn Tool + '_>> {
        self.effort.at(moment).map(|tool| Box::new(tool) as Box<dyn Tool + '_>)
    }
    fn steps(&self) -> Vec<f64> {
        self.effort.steps()
    }
    fn coverage(&self) -> ink_cli::Coverage {
        let (span, goes_on) = self.effort.span();
        // `books()` computes the balance check and populates `balanced()`.
        let unbalanced = self.effort.books();
        let (balanced, balanced_moments) = self.effort.balanced();
        ink_cli::Coverage {
            span,
            goes_on,
            loaded: self.effort.loaded(),
            holds: self.effort.holds(),
            unheld: self.effort.unheld(),
            assumed: self.effort.assumed(),
            unbalanced,
            balanced,
            balanced_moments,
            loads_left: self.effort.loads_left(),
        }
    }
}

pub fn solvers<'a>(view: &'a RefCell<ModelView>, top: &str) -> Result<Box<dyn ink_cli::Solvers + 'a>, String> {
    Ok(Box::new(Sim { effort: ink_effort::Effort::new(view, top)?, studies: ink_study::Studies::new(view, top) }))
}
