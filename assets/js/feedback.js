import {
  feedbackReady, feedbackPostingEnabled, feedbackApi, feedbackClientId,
} from "./feedback-client.js";

const CATEGORY = { bug: "작동 오류", content: "내용 오류", idea: "개선 제안", question: "질문", other: "자유 의견" };
const STATUS = { received: "접수", reviewing: "검토 중", done: "반영 완료" };
const home = document.querySelector("[data-feedback-home]");
const board = document.querySelector("[data-feedback-board]");
const dateText = value => new Date(value).toLocaleDateString("ko-KR", {
  year: "numeric", month: "short", day: "numeric",
});

function element(tag, className = "", value = null) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (value !== null) node.textContent = value;
  return node;
}
function showNotice(target, text, failure = false) {
  if (!target) return;
  target.textContent = text;
  target.hidden = !text;
  target.classList.toggle("feedback-notice--error", failure);
}
function showDialog(dialog) {
  const previousFocus = document.activeElement;
  document.body.append(dialog);
  dialog.addEventListener("close", () => {
    dialog.remove();
    if (previousFocus instanceof HTMLElement) previousFocus.focus();
  }, { once: true });
  if (typeof dialog.showModal === "function") dialog.showModal();
  else dialog.setAttribute("open", "");
  dialog.querySelectorAll("[data-close]").forEach(button => button.addEventListener("click", () => dialog.close()));
}

function postCard(post, homeSummary = false) {
  const item = element("li", "feedback-post");
  const button = element("button", "feedback-post__open");
  button.type = "button";
  const heading = element("span", "feedback-post__title", post.title);

  if (homeSummary) {
    // The portal homepage previews only the title, author and publication date.
    // Categories, related resource, status and teacher replies remain in the detail view.
    const byline = element("span", "feedback-post__byline");
    const author = element("span", "feedback-post__author", post.author_name || "익명");
    const date = element("time", "feedback-post__date", dateText(post.created_at));
    const timestamp = new Date(post.created_at);
    if (!Number.isNaN(timestamp.getTime())) date.dateTime = timestamp.toISOString();
    byline.append(author, date);
    button.append(heading, byline);
  } else {
    const meta = element("span", "feedback-post__meta");
    meta.textContent = [CATEGORY[post.category] || "의견", post.resource_code === "portal" ? "전체 포털" : post.resource_code,
      post.author_name, dateText(post.created_at)].join(" | ");
    const lower = element("span", "feedback-post__status", STATUS[post.status] || "접수");
    if (post.reply) lower.textContent += " | 교사 답변";
    button.append(heading, meta, lower);
  }

  button.addEventListener("click", () => openDetail(post.id));
  item.append(button);
  return item;
}

function initCompose() {
  if (!feedbackPostingEnabled) return;
  const dialog = element("dialog", "feedback-dialog");
  dialog.innerHTML = [
    '<form class="feedback-form" novalidate>',
    '<div class="feedback-dialog__top"><h2>의견 남기기</h2><button type="button" data-close class="feedback-close" aria-label="닫기">×</button></div>',
    '<p class="feedback-help">글을 올리면 누구나 바로 읽을 수 있습니다. 개인정보나 다른 사람의 실명은 쓰지 마세요.</p>',
    '<fieldset class="feedback-fieldset"><legend>작성자 표시</legend>',
    '<label><input type="radio" name="identity" value="anonymous" checked> 익명</label>',
    '<label><input type="radio" name="identity" value="named"> 이름 또는 닉네임</label></fieldset>',
    '<label class="feedback-field feedback-nickname" hidden>표시할 이름 또는 닉네임<input name="author" maxlength="24" autocomplete="nickname" placeholder="24자 이내"></label>',
    '<div class="feedback-form__row"><label class="feedback-field">분류<select name="category">',
    '<option value="idea">개선 제안</option><option value="bug">작동 오류</option>',
    '<option value="content">내용 오류</option><option value="question">질문</option><option value="other">자유 의견</option>',
    '</select></label><label class="feedback-field">관련 자료 번호 (선택)<input name="resource" maxlength="3" placeholder="예: A3 또는 B4"></label></div>',
    '<label class="feedback-field">제목<input name="title" required minlength="2" maxlength="80" placeholder="어떤 의견인가요?"></label>',
    '<label class="feedback-field">내용<textarea name="body" required minlength="5" maxlength="1500" rows="6" placeholder="의견을 구체적으로 적어 주세요."></textarea></label>',
    '<label class="feedback-field">게시글 비밀번호<input name="password" type="password" required minlength="6" maxlength="64" autocomplete="new-password" placeholder="내 글을 지울 때 필요해요."></label>',
    '<p class="feedback-help">서버에는 비밀번호를 해시 값으로 바꿔 저장해요. 비밀번호를 잊으면 직접 글을 지울 수 없어요.</p>',
    '<label class="feedback-trap" aria-hidden="true">웹사이트<input name="website" tabindex="-1" autocomplete="off"></label>',
    '<p class="feedback-notice" role="status" aria-live="polite" data-notice hidden></p>',
    '<div class="feedback-actions"><button type="button" data-close class="feedback-button feedback-button--secondary">취소</button>',
    '<button type="submit" class="feedback-button feedback-button--primary">공개로 올리기</button></div>',
    '</form>',
  ].join("");
  const form = dialog.querySelector("form");
  const notice = dialog.querySelector("[data-notice]");
  const nickname = dialog.querySelector(".feedback-nickname");
  const nameInput = form.elements.namedItem("author");
  form.addEventListener("change", event => {
    if (event.target.name === "identity") {
      const named = form.elements.namedItem("identity").value === "named";
      nickname.hidden = !named;
      nameInput.required = named;
    }
  });

  showDialog(dialog);
  if (!feedbackReady) {
    showNotice(notice, "게시판을 준비하고 있어요. 잠시 후 다시 열어 주세요.", true);
    form.querySelector('[type="submit"]').disabled = true;
    return;
  }
  form.addEventListener("submit", async event => {
    event.preventDefault();
    const named = form.elements.namedItem("identity").value === "named";
    const code = String(form.elements.namedItem("resource").value || "").trim().toUpperCase();
    const title = String(form.elements.namedItem("title").value || "").trim();
    const body = String(form.elements.namedItem("body").value || "").trim();
    const password = String(form.elements.namedItem("password").value || "");
    const author = String(nameInput.value || "").trim();
    if (named && (!author || author.length > 24)) return showNotice(notice, "작성자 이름을 확인해 주세요.", true);
    if (code && !/^[ABC][1-9][0-9]?$/.test(code))
      return showNotice(notice, "자료 번호는 A3, B4, C2와 같이 입력해 주세요.", true);
    if (title.length < 2 || title.length > 80 || body.length < 5 || body.length > 1500)
      return showNotice(notice, "제목은 2~80자, 내용은 5~1500자로 입력해 주세요.", true);
    if (password.length < 6 || password.length > 64)
      return showNotice(notice, "게시글 비밀번호는 6~64자로 입력해 주세요.", true);
    const submit = form.querySelector('[type="submit"]');
    submit.disabled = true;
    showNotice(notice, "글을 올리고 있어요.");
    try {
      const result = await feedbackApi("create", { body: {
        category: form.elements.namedItem("category").value,
        is_anonymous: !named, author_name: author, resource_code: code || "portal",
        title, body, password,
        website: form.elements.namedItem("website").value,
        client_id: feedbackClientId(),
      } });
      dialog.close();
      if (home && !board) {
        location.href = "/feedback/?post=" + encodeURIComponent(result.post.id);
      } else {
        await refreshBoard();
        openDetail(result.post.id);
      }
    } catch (error) {
      showNotice(notice, error.message, true);
    } finally {
      submit.disabled = false;
    }
  });
}

async function openDetail(id) {
  const dialog = element("dialog", "feedback-dialog");
  dialog.innerHTML = [
    '<article class="feedback-detail"><div class="feedback-dialog__top"><h2 data-title>의견 읽기</h2>',
    '<button type="button" data-close class="feedback-close" aria-label="닫기">×</button></div>',
    '<p class="feedback-post__meta" data-meta></p>',
    '<p class="feedback-detail__body" data-body></p>',
    '<section class="feedback-reply" data-reply hidden><h3>선생님 답변</h3><p data-reply-text></p></section>',
    '<p class="feedback-notice" data-notice role="status"></p>',
    '<div class="feedback-actions"><button type="button" data-report class="feedback-button feedback-button--secondary">신고</button>',
    '<button type="button" data-delete class="feedback-button feedback-button--secondary">내 글 삭제</button>',
    '<button type="button" data-close class="feedback-button feedback-button--primary">닫기</button></div>',
    '</article>',
  ].join("");
  showDialog(dialog);
  const notice = dialog.querySelector("[data-notice]");
  showNotice(notice, "글을 불러오고 있어요.");
  try {
    const { post } = await feedbackApi("detail", { params: { id } });
    dialog.querySelector("[data-title]").textContent = post.title;
    dialog.querySelector("[data-meta]").textContent = [CATEGORY[post.category], post.resource_code === "portal" ? "전체 포털" : post.resource_code,
      post.author_name, dateText(post.created_at), STATUS[post.status]].join(" | ");
    dialog.querySelector("[data-body]").textContent = post.body;
    const replyBox = dialog.querySelector("[data-reply]");
    if (post.reply) {
      replyBox.hidden = false;
      replyBox.querySelector("[data-reply-text]").textContent = post.reply.body;
    }
    showNotice(notice, "");
    dialog.querySelector("[data-report]").addEventListener("click", () => openReport(id));
    dialog.querySelector("[data-delete]").addEventListener("click", () => openDelete(id, dialog));
  } catch (error) {
    showNotice(notice, error.message, true);
    dialog.querySelector("[data-report]").disabled = true;
    dialog.querySelector("[data-delete]").disabled = true;
  }
}
function openReport(id) {
  const dialog = element("dialog", "feedback-dialog feedback-dialog--small");
  dialog.innerHTML = [
    '<form class="feedback-form"><div class="feedback-dialog__top"><h2>게시글 신고</h2>',
    '<button type="button" data-close class="feedback-close" aria-label="닫기">×</button></div>',
    '<label class="feedback-field">신고 사유<select name="reason">',
    '<option value="spam">광고 또는 도배</option><option value="abuse">비방 또는 부적절한 표현</option>',
    '<option value="privacy">개인정보 노출</option><option value="other">기타</option></select></label>',
    '<p class="feedback-help">신고한 글은 관리자가 확인해요. 신고만으로 글이 지워지지는 않아요.</p>',
    '<label class="feedback-trap" aria-hidden="true">웹사이트<input name="website" tabindex="-1" autocomplete="off"></label>',
    '<p data-notice class="feedback-notice" role="status" hidden></p>',
    '<div class="feedback-actions"><button type="button" data-close class="feedback-button feedback-button--secondary">취소</button>',
    '<button type="submit" class="feedback-button feedback-button--primary">신고하기</button></div></form>',
  ].join("");
  showDialog(dialog);
  const notice = dialog.querySelector("[data-notice]");
  dialog.querySelector("form").addEventListener("submit", async event => {
    event.preventDefault();
    const button = dialog.querySelector('[type="submit"]');
    button.disabled = true;
    try {
      await feedbackApi("report", { body: {
        id, reason: dialog.querySelector("select").value,
        website: dialog.querySelector('[name="website"]').value,
        client_id: feedbackClientId(),
      } });
      showNotice(notice, "신고를 보냈어요.");
      button.textContent = "신고 완료";
    } catch (error) {
      showNotice(notice, error.message, true);
      button.disabled = false;
    }
  });
}
function openDelete(id, parentDialog) {
  const dialog = element("dialog", "feedback-dialog feedback-dialog--small");
  dialog.innerHTML = [
    '<form class="feedback-form"><div class="feedback-dialog__top"><h2>내 글 삭제</h2>',
    '<button type="button" data-close class="feedback-close" aria-label="닫기">×</button></div>',
    '<p class="feedback-help">글을 지우면 선생님의 답변도 함께 사라집니다. 지운 글과 답변은 복구할 수 없습니다.</p>',
    '<label class="feedback-field">작성할 때 설정한 비밀번호<input type="password" name="password" required minlength="6" maxlength="64"></label>',
    '<p data-notice class="feedback-notice" role="status" hidden></p>',
    '<div class="feedback-actions"><button type="button" data-close class="feedback-button feedback-button--secondary">취소</button>',
    '<button type="submit" class="feedback-button feedback-button--danger">영구 삭제</button></div></form>',
  ].join("");
  showDialog(dialog);
  const notice = dialog.querySelector("[data-notice]");
  dialog.querySelector("form").addEventListener("submit", async event => {
    event.preventDefault();
    const button = dialog.querySelector('[type="submit"]');
    button.disabled = true;
    try {
      await feedbackApi("delete", { body: {
        id, password: dialog.querySelector('[name="password"]').value,
        client_id: feedbackClientId(),
      } });
      dialog.close();
      parentDialog.close();
      await refreshBoard();
      await refreshHome();
    } catch (error) {
      showNotice(notice, error.message, true);
      button.disabled = false;
    }
  });
}
async function refreshHome() {
  if (!home) return;
  const list = home.querySelector("[data-feedback-recent]");
  list.replaceChildren();
  if (!feedbackReady) return list.append(element("li", "feedback-empty", "게시판을 준비하고 있어요."));
  try {
    const { posts } = await feedbackApi("list", { params: { offset: 0 } });
    const recent = posts.slice(0, 2);
    if (!recent.length) list.append(element("li", "feedback-empty",
      feedbackPostingEnabled ? "첫 의견을 남겨 주세요." : "아직 올라온 의견이 없어요."));
    else list.append(...recent.map(post => postCard(post, true)));
  } catch {
    list.append(element("li", "feedback-empty", "의견을 불러오지 못했어요. 잠시 후 새로고침해 주세요."));
  }
}
let boardOffset = 0;
async function refreshBoard(append = false) {
  if (!board) return;
  const list = board.querySelector("[data-feedback-list]");
  const more = board.querySelector("[data-feedback-more]");
  const notice = board.querySelector("[data-feedback-notice]");
  if (!append) { boardOffset = 0; list.replaceChildren(); }
  if (!feedbackReady) {
    showNotice(notice, "게시판을 준비하고 있어요. 잠시 후 다시 열어 주세요.", true);
    more.hidden = true;
    return;
  }
  more.disabled = true;
  showNotice(notice, "");
  try {
    const { posts, has_more } = await feedbackApi("list", { params: { offset: boardOffset } });
    if (!append && !posts.length) list.append(element("li", "feedback-empty",
      feedbackPostingEnabled ? "아직 의견이 없어요. 첫 의견을 남겨 보세요." : "아직 공개된 의견이 없어요."));
    list.append(...posts.map(post => postCard(post)));
    boardOffset += posts.length;
    more.hidden = !has_more;
  } catch (error) {
    showNotice(notice, error.message, true);
  } finally {
    more.disabled = false;
  }
}
if (home || board) {
  document.querySelectorAll("[data-feedback-compose]").forEach(button => {
    if (feedbackPostingEnabled) {
      button.disabled = false;
      button.textContent = "＋ 의견 남기기";
      button.addEventListener("click", initCompose);
      return;
    }
    button.disabled = true;
    button.textContent = "의견 작성 준비 중";
    button.title = "안전 점검이 끝나면 의견을 남길 수 있어요.";
  });
  document.querySelectorAll("[data-feedback-intro]").forEach(node => {
    node.textContent = feedbackPostingEnabled
      ? "궁금한 점이나 고치면 좋을 점을 알려 주세요. 글을 올리면 바로 공개됩니다."
      : "공개된 의견은 지금 읽을 수 있어요. 안전 점검이 끝나면 글을 쓸 수 있어요.";
  });
  if (home) refreshHome();
  if (board) {
    refreshBoard();
    board.querySelector("[data-feedback-more]")?.addEventListener("click", () => refreshBoard(true));
    const params = new URLSearchParams(location.search);
    if (params.has("post") && feedbackReady) openDetail(params.get("post"));
  }
}
