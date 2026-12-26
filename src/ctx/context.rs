//! The context an operation runs under. Its fields are private to this module, so the rest of the
//! kernel reaches them only through the helpers below.

use std::cell::Cell;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use crate::{Error, Result};

/// What an operation is told by, and tells, its caller: whether to stop, and how far it has got.
///
/// Clones share one run. A caller makes a context with [`Ctx::new`], gives a clone to the thread
/// that runs an operation, and keeps one to [`cancel`](Ctx::cancel) it or read its
/// [`progress`](Ctx::progress). An operation's result never depends on the context it ran under.
#[derive(Clone, Debug)]
pub struct Ctx {
    /// The state of the current run, shared by every clone. A reset replaces it.
    run: Option<Arc<RunState>>,
    /// Whether operations given this context write progress.
    reports: bool,
}

/// What one run shares between the clones of its context.
#[derive(Debug, Default)]
#[repr(align(64))]
struct RunState {
    canceled: AtomicBool,
    /// Stage in the top 8 bits, the total in the next 28 and the count done in the lowest 28, so
    /// that one load reads all three as they were at one instant.
    progress: AtomicU64,
    /// How much work the run may take, 0 for any, and how much it took.
    limit: u64,
    spent: AtomicU64,
    /// Tests only: the poll at which this run cancels itself, counted from 1; 0 for none.
    #[cfg(test)]
    cancel_at: AtomicU64,
    #[cfg(test)]
    polls: AtomicU64,
}

/// The largest count `done` and `total` hold.
const MASK: u64 = (1 << 28) - 1;

thread_local! {
    /// What was done since the last poll, and how much may be, where a run counts that: see
    /// [`Ctx::counted`].
    static TALLY: Cell<Option<Tally>> = const { Cell::new(None) };
}

#[derive(Clone, Copy)]
struct Tally {
    done: u64,
    most: u64,
}

/// How much [`tally`] counts for one work: so many that this is about a microsecond.
const TALLIES: u64 = 400;

/// How much of that one work is that is asked for where everything is counted: most of what it stands
/// for is counted already.
const ASKED: u64 = 40;

/// What is thrown to leave a step that was more than its run may take.
struct Stopped;

/// Counts something that is done very often and knows no context, such as finding a place on a
/// curve: about one for each two nanoseconds. Once it is more than the run may take, it goes straight
/// back to [`Ctx::counted`], or at the next poll where nothing can unwind, as in WebAssembly.
pub(crate) fn tally(times: u64) {
    let Some(mut tally) = TALLY.get() else {
        return;
    };
    tally.done += times;
    TALLY.set(Some(tally));
    if cfg!(panic = "unwind") && tally.done > tally.most {
        resume_unwind(Box::new(Stopped));
    }
}

/// Whether [`Ctx::counted`] is running, so that nothing is given to another thread.
pub(crate) fn is_counted() -> bool {
    TALLY.get().is_some()
}

impl Ctx {
    /// The empty context every function outside [`crate::ctx`] runs under: it is never canceled,
    /// records no progress and allocates nothing.
    pub const NONE: Ctx = Ctx {
        run: None,
        reports: false,
    };

    /// A context that this value, or any clone of it, can cancel and read.
    #[must_use]
    pub fn new() -> Ctx {
        Ctx {
            run: Some(Arc::default()),
            reports: true,
        }
    }

    /// A context whose run is canceled once it took more than `limit` work. Work is counted by what
    /// is done, about a microsecond or a few for each one, and not by the time it takes, so an
    /// operation that is counted as it goes stops at the same input on every machine, on any number
    /// of threads.
    #[must_use]
    pub fn with_limit(limit: u64) -> Ctx {
        let run = RunState {
            limit,
            ..RunState::default()
        };
        Ctx {
            run: Some(Arc::new(run)),
            reports: true,
        }
    }

    /// Runs `work` on this thread alone, and counts to this run all that it does: also what polls no
    /// context or another one, and what a long step between two polls is made of. So the limit stops
    /// anything that takes long, and is passed by the same work on every machine:
    /// [`Error::Canceled`], whatever came of it.
    pub fn counted<T>(&self, work: impl FnOnce() -> T) -> Result<T> {
        struct Before(Option<Tally>);
        impl Drop for Before {
            fn drop(&mut self) {
                TALLY.set(self.0);
            }
        }
        let _before = Before(TALLY.replace(Some(Tally {
            done: 0,
            most: u64::MAX,
        })));
        self.spend(0)?;
        match catch_unwind(AssertUnwindSafe(work)) {
            Ok(out) => self.spend(0).map(|()| out),
            Err(thrown) if thrown.is::<Stopped>() => {
                let _ = self.spend(0);
                Err(Error::Canceled)
            }
            Err(panic) => resume_unwind(panic),
        }
    }

    /// How much work this run took, where it has a limit.
    #[must_use]
    pub fn spent(&self) -> u64 {
        self.run
            .as_ref()
            .map_or(0, |run| run.spent.load(Ordering::Relaxed))
    }

    /// Asks every operation in this run to stop. Each returns [`Error::Canceled`] at its next
    /// poll. The run stays canceled; [`reset`](Ctx::reset) starts a new one.
    pub fn cancel(&self) {
        if let Some(run) = &self.run {
            run.canceled.store(true, Ordering::Relaxed);
        }
    }

    /// Cancels this run, then readies the context for a new one, whose cancellation is new and
    /// whose progress is idle. Clones made before stay with the run that was canceled, so an
    /// operation started with one of them stops however late it polls.
    pub fn reset(&mut self) {
        self.cancel();
        if let Some(run) = &self.run {
            self.run = Ctx::with_limit(run.limit).run;
        }
    }

    /// Whether this run has been canceled.
    #[must_use]
    pub fn is_canceled(&self) -> bool {
        self.run
            .as_ref()
            .is_some_and(|run| run.canceled.load(Ordering::Relaxed))
    }

    /// Where the operation in this run has got to, read at one instant.
    #[must_use]
    pub fn progress(&self) -> Progress {
        let word = self
            .run
            .as_ref()
            .map_or(0, |run| run.progress.load(Ordering::Relaxed));
        let total = ((word >> 28) & MASK) as u32;
        Progress {
            stage: Stage::from_u8((word >> 56) as u8),
            done: (word & MASK) as u32,
            total: (total != 0).then_some(total),
        }
    }

    /// Whether anyone can cancel or watch this context: false for [`Ctx::NONE`].
    pub(crate) fn is_watched(&self) -> bool {
        self.run.is_some()
    }

    /// `Err(Error::Canceled)` once this run is canceled. Called at the top of each iteration of
    /// a loop whose iteration costs microseconds or more, never in a tight loop. It counts as one
    /// work, so not where another number of threads would poll another number of times: there
    /// [`Ctx::look`] is for.
    pub(crate) fn poll(&self) -> Result<()> {
        self.spend(1)
    }

    /// [`Ctx::poll`] for what is `work` times as much.
    pub fn spend(&self, work: u64) -> Result<()> {
        if let Some(run) = &self.run
            && run.limit > 0
        {
            let tally = TALLY.get();
            let done = tally.map_or(0, |tally| tally.done + ASKED * work);
            let work = tally.map_or(work, |_| done / TALLIES);
            let spent = run.spent.fetch_add(work, Ordering::Relaxed) + work;
            if spent > run.limit {
                self.cancel();
            }
            if tally.is_some() {
                TALLY.set(Some(Tally {
                    done: done % TALLIES,
                    most: (run.limit.saturating_sub(spent) + 1) * TALLIES,
                }));
            }
        }
        self.look()
    }

    /// [`Ctx::poll`] of what is not counted.
    pub(crate) fn look(&self) -> Result<()> {
        #[cfg(test)]
        if let Some(run) = &self.run {
            let at = run.cancel_at.load(Ordering::Relaxed);
            if at != 0 && run.polls.fetch_add(1, Ordering::Relaxed) + 1 >= at {
                self.cancel();
            }
        }
        if self.is_canceled() {
            Err(Error::Canceled)
        } else {
            Ok(())
        }
    }

    /// Starts `stage`, whose items number `total` where that is known. The count done starts at 0.
    pub(crate) fn enter(&self, stage: Stage, total: Option<usize>) {
        if let (true, Some(run)) = (self.reports, &self.run) {
            let total = total.map_or(0, |n| (n as u64).min(MASK));
            run.progress
                .store((stage as u64) << 56 | total << 28, Ordering::Relaxed);
        }
    }

    /// Records one more item of the current stage finished.
    pub(crate) fn advance(&self) {
        if let (true, Some(run)) = (self.reports, &self.run) {
            // A count past the field's width would carry into the total, so it stops there.
            let _ = run
                .progress
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |word| {
                    (word & MASK < MASK).then_some(word + 1)
                });
        }
    }

    /// `items`, reported as `stage`: the stage starts with their number as its total, and each
    /// item counts as done when the loop asks for the next, or ends. A loop left early, by `?` or
    /// `break`, leaves the item it was on uncounted.
    pub(crate) fn counting<I: ExactSizeIterator>(&self, stage: Stage, items: I) -> Counting<'_, I> {
        self.enter(stage, Some(items.len()));
        Counting {
            ctx: self,
            items,
            started: false,
        }
    }

    /// `out`, the result of an operation run under this context, having marked the operation
    /// [`Stage::Done`] where it succeeded. Each public function of [`crate::ctx`] ends with this;
    /// one that calls another calls the `_in` function behind it, which does not, so a run is
    /// done only when its outermost operation is.
    pub(crate) fn finish<T>(&self, out: Result<T>) -> Result<T> {
        if out.is_ok() {
            self.enter(Stage::Done, Some(1));
            self.advance();
        }
        out
    }

    /// The same run without progress, for one operation to call another: the callee can be
    /// canceled with its caller, but cannot overwrite the caller's progress.
    #[must_use]
    pub(crate) fn clone_without_progress(&self) -> Ctx {
        Ctx {
            run: self.run.clone(),
            reports: false,
        }
    }

    /// Tests only: a context that cancels itself at its `n`-th poll, counted from 1.
    #[cfg(test)]
    #[must_use]
    pub(crate) fn canceling_at(n: u64) -> Ctx {
        let ctx = Ctx::new();
        if let Some(run) = &ctx.run {
            run.cancel_at.store(n, Ordering::Relaxed);
        }
        ctx
    }

    /// Tests only: how many times this run has been polled, where it counts them.
    #[cfg(test)]
    #[must_use]
    pub(crate) fn polls(&self) -> u64 {
        self.run
            .as_ref()
            .map_or(0, |run| run.polls.load(Ordering::Relaxed))
    }
}

/// The iterator [`Ctx::counting`] gives.
pub(crate) struct Counting<'a, I> {
    ctx: &'a Ctx,
    items: I,
    /// Whether the last item given is still to be counted.
    started: bool,
}

impl<I: Iterator> Iterator for Counting<'_, I> {
    type Item = I::Item;

    fn next(&mut self) -> Option<I::Item> {
        if self.started {
            self.ctx.advance();
        }
        let next = self.items.next();
        self.started = next.is_some();
        next
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.items.size_hint()
    }
}

impl Default for Ctx {
    fn default() -> Ctx {
        Ctx::new()
    }
}

/// A reading of a context's progress: plain numbers, safe to keep or compare.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Progress {
    pub stage: Stage,
    /// Items of this stage finished: solids or faces, as the stage says.
    pub done: u32,
    /// Items in this stage, where the operation knows how many.
    pub total: Option<u32>,
}

impl Progress {
    /// Done over total, from 0 to 1, for a bar; `None` where the total is not known.
    #[must_use]
    pub fn fraction(&self) -> Option<f64> {
        self.total
            .map(|total| f64::from(self.done.min(total)) / f64::from(total))
    }
}

/// What an operation is doing, as a label to show a person. Stages are added as operations come to
/// report them, so a match on one needs a fallback arm.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Stage {
    /// Nothing reported: no operation has started, or the context records none.
    Idle = 0,
    /// Parsing a file. Counts nothing.
    Reading = 1,
    /// Building each distinct solid of a file. Counts solids.
    Building = 2,
    /// Testing each placed solid of a file and placing it. Counts placed solids.
    Checking = 3,
    /// Writing each face of a file. Counts faces.
    Writing = 4,
    /// The operation finished. Reads 1 of 1.
    Done = 5,
    /// Meshing each face. Counts faces.
    Meshing = 6,
    /// A boolean finding where the faces of its inputs meet. Counts pairs of faces whose boxes
    /// meet.
    Intersecting = 7,
    /// A boolean cutting each face of its inputs along where they meet. Counts faces.
    Cutting = 8,
    /// A boolean choosing which pieces of each face to keep, before sewing them into the result.
    /// Counts faces.
    Sewing = 9,
    /// A run of booleans, as one union of many solids. Counts booleans; each reports nothing of
    /// its own.
    Combining = 10,
    /// Moving faces by a distance, as an offset or a thickening does, with the booleans that
    /// takes. Counts nothing.
    Offsetting = 11,
    /// Sweeping a solid along a motion, with the booleans that takes. Counts nothing.
    Sweeping = 12,
    /// Probing a solid's mesh, as finding its thin places does. Counts faces.
    Probing = 13,
    /// Deleting faces and closing the gap they leave, with the booleans that takes. Counts
    /// nothing.
    Deleting = 14,
    /// Integrating the faces of an arena for its area, volume or mass properties. Counts faces.
    Measuring = 15,
    /// Rounding or chamfering edges, with the fits and booleans that takes. Counts nothing.
    Blending = 16,
}

impl Stage {
    /// The stage stored as `n`; a number no stage has reads as [`Stage::Idle`].
    fn from_u8(n: u8) -> Stage {
        match n {
            1 => Stage::Reading,
            2 => Stage::Building,
            3 => Stage::Checking,
            4 => Stage::Writing,
            5 => Stage::Done,
            6 => Stage::Meshing,
            7 => Stage::Intersecting,
            8 => Stage::Cutting,
            9 => Stage::Sewing,
            10 => Stage::Combining,
            11 => Stage::Offsetting,
            12 => Stage::Sweeping,
            13 => Stage::Probing,
            14 => Stage::Deleting,
            15 => Stage::Measuring,
            16 => Stage::Blending,
            _ => Stage::Idle,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_empty_context_is_a_constant_that_does_nothing() {
        const EMPTY: Ctx = Ctx::NONE;
        let mut ctx = EMPTY.clone();
        ctx.cancel();
        ctx.reset();
        ctx.enter(Stage::Building, Some(3));
        ctx.advance();
        assert!(!ctx.is_canceled());
        assert_eq!(ctx.poll(), Ok(()));
        let idle = Progress {
            stage: Stage::Idle,
            done: 0,
            total: None,
        };
        assert_eq!(ctx.progress(), idle);
        assert_eq!(idle.fraction(), None);
    }

    #[test]
    fn a_clone_shares_cancellation_and_progress() {
        let ctx = Ctx::new();
        let ui = ctx.clone();
        ctx.enter(Stage::Building, Some(4));
        ctx.advance();
        ctx.advance();
        assert_eq!(
            ui.progress(),
            Progress {
                stage: Stage::Building,
                done: 2,
                total: Some(4)
            }
        );
        assert_eq!(ui.progress().fraction(), Some(0.5));
        assert_eq!(ctx.poll(), Ok(()));
        ui.cancel();
        assert!(ctx.is_canceled());
        assert_eq!(ctx.poll(), Err(Error::Canceled));
    }

    #[test]
    fn a_reset_cancels_the_old_run_and_readies_the_context() {
        let mut ctx = Ctx::new();
        let old_run = ctx.clone();
        ctx.enter(Stage::Checking, Some(5));
        ctx.advance();
        ctx.reset();
        assert!(old_run.is_canceled() && !ctx.is_canceled());
        assert_eq!(old_run.progress().done, 1);
        assert_eq!(ctx.progress().stage, Stage::Idle);
        assert_eq!(old_run.poll(), Err(Error::Canceled));
        assert_eq!(ctx.poll(), Ok(()));
    }

    #[test]
    fn a_run_is_canceled_past_its_limit_whichever_clone_works() {
        let mut ctx = Ctx::with_limit(5);
        let other = ctx.clone_without_progress();
        assert_eq!(ctx.spend(3), Ok(()));
        assert_eq!(other.spend(2), Ok(()));
        assert_eq!(ctx.look(), Ok(()));
        assert_eq!(other.poll(), Err(Error::Canceled));
        assert_eq!(ctx.look(), Err(Error::Canceled));
        // The next run may take as much again.
        ctx.reset();
        assert_eq!(ctx.spend(5), Ok(()));
        assert_eq!(ctx.poll(), Err(Error::Canceled));
    }

    #[test]
    fn a_counted_run_is_stopped_by_what_polls_nothing_and_counts_the_same_every_time() {
        let work = |times: u64| (0..times).for_each(|_| tally(TALLIES));
        let ctx = Ctx::with_limit(1000);
        // What nobody asked for is counted when it is done, and only in there.
        work(10_000);
        assert_eq!(ctx.counted(|| work(400)), Ok(()));
        work(10_000);
        assert_eq!(ctx.spent(), 400);
        let seen = ctx.counted(|| {
            work(100);
            let polled = Ctx::NONE.poll().and_then(|()| ctx.spend(0));
            (polled, ctx.spent(), crate::threads::offered())
        });
        assert_eq!(seen, Ok((Ok(()), 500, 1)));
        // It does not wait for the next poll, nor for its end.
        let mut left = u64::MAX;
        let stopped = ctx.counted(|| {
            left = 1_000_000;
            while left > 0 {
                work(1);
                left -= 1;
            }
        });
        assert_eq!(stopped, Err(Error::Canceled));
        assert!((999_400..1_000_000).contains(&left), "{left}");
        assert!(ctx.is_canceled() && !is_counted());
        assert_eq!(ctx.counted(|| ()), Err(Error::Canceled));
        // Without a limit nothing is too much.
        assert_eq!(Ctx::NONE.counted(|| work(2000)), Ok(()));
    }

    #[test]
    fn a_context_without_progress_is_canceled_with_its_caller_but_writes_nothing() {
        let ctx = Ctx::new();
        ctx.enter(Stage::Building, Some(2));
        let inner = ctx.clone_without_progress();
        inner.enter(Stage::Checking, Some(9));
        inner.advance();
        assert_eq!(ctx.progress().stage, Stage::Building);
        assert_eq!(ctx.progress().done, 0);
        ctx.cancel();
        assert_eq!(inner.poll(), Err(Error::Canceled));
    }

    #[test]
    fn workers_on_several_threads_lose_no_count() {
        let ctx = Ctx::new();
        ctx.enter(Stage::Building, Some(4000));
        let work = || (0..1000).for_each(|_| ctx.advance());
        std::thread::scope(|scope| {
            for _ in 0..4 {
                // A target without threads, as WebAssembly without them, refuses the spawn: the
                // work then runs here, as the kernel's own workers do.
                if std::thread::Builder::new()
                    .spawn_scoped(scope, work)
                    .is_err()
                {
                    work();
                }
            }
        });
        assert_eq!(ctx.progress().done, 4000);
        assert_eq!(ctx.progress().fraction(), Some(1.0));
    }

    #[test]
    fn counts_stop_at_the_field_width_rather_than_carry_into_the_total() {
        let ctx = Ctx::new();
        ctx.enter(Stage::Checking, Some(usize::MAX));
        if let Some(run) = &ctx.run {
            run.progress.fetch_add(MASK - 1, Ordering::Relaxed);
        }
        ctx.advance();
        ctx.advance();
        let p = ctx.progress();
        assert_eq!(
            (p.stage, p.done, p.total),
            (Stage::Checking, MASK as u32, Some(MASK as u32))
        );
    }

    #[test]
    fn a_counted_loop_counts_each_item_once_it_is_done() {
        let ctx = Ctx::new();
        let mut seen = Vec::new();
        for x in ctx.counting(Stage::Building, [10, 20, 30].into_iter()) {
            // Within the loop, the items before this one are done.
            seen.push((x, ctx.progress().done));
        }
        assert_eq!(seen, [(10, 0), (20, 1), (30, 2)]);
        assert_eq!(ctx.progress().done, 3);
        assert_eq!(ctx.progress().total, Some(3));
        // Left early, the item it was on is not counted.
        for x in ctx.counting(Stage::Checking, [1, 2, 3].into_iter()) {
            if x == 2 {
                break;
            }
        }
        assert_eq!(
            (ctx.progress().stage, ctx.progress().done),
            (Stage::Checking, 1)
        );
        // An empty loop is a stage with nothing in it, and no total.
        for () in ctx.counting(Stage::Writing, std::iter::empty()) {}
        assert_eq!(ctx.progress().done, 0);
        assert_eq!(ctx.progress().total, None);
    }

    #[test]
    fn a_context_crosses_threads() {
        fn shared<T: Send + Sync + 'static>() {}
        shared::<Ctx>();
    }

    #[test]
    fn the_test_hook_cancels_at_the_poll_it_names() {
        let ctx = Ctx::canceling_at(3);
        assert_eq!(ctx.poll(), Ok(()));
        assert_eq!(ctx.poll(), Ok(()));
        assert_eq!(ctx.poll(), Err(Error::Canceled));
        assert_eq!(ctx.polls(), 3);
    }
}
