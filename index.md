---
layout: default
title: 과학 수업 포털
nav_exclude: true
description: 질문하고, 관찰하고, 데이터로 설명하는 과학 수업 공간
og_title: HAFS BIOLOGY LAB
og_description: EXPLORE / MODEL / ANALYZE / EXPLAIN
og_image: /assets/images/hafs-biology-lab-og.png
og_image_alt: HAFS BIOLOGY LAB
---

{%- comment -%}
  포털 홈. 학생이 "내 수업"을 먼저 고르고, 그 수업의 자료를 여는 구조다.
  스타일은 assets/css/portal.css 의 "메인 포털" 부분 참고.

  자료 번호 — 수업 시간에 "B4 열어 보세요"처럼 부르기 위한 번호
    수업마다 글자 하나, 자료마다 그 뒤에 1, 2, 3 … 을 붙인다.
      A  #ecosystem      통합과학2      .course--eco  (초록)
      B  #molecular      기초 생화학    .course--mol  (파랑)
      C  #bioinformatics 생물정보학     .course--bio  (주황)
      D  #gene-editing   유전자 편집    .course--gene (보라)
    - 번호는 화면의 배지(.res__code)와 칸의 id 가 같다.
      suimaire.github.io/#B4 로 열면 그 자료로 바로 내려가 테두리가 강조된다.
    - 이미 수업에서 쓴 번호가 바뀌지 않도록, 새 자료는 각 수업의 맨 뒤에 추가한다.
    - 수업 글자는 사이드바(_config.yml nav_external_links 의 code)와 맞춘다.
    - PCR 학습지(bioinformatics/pcr-primer-design.html) 상단에도 "C2" 가 적혀 있다.
  #ecosystem 등 영역 id 는 사이드바와 PCR 학습지의 "← 포털" 링크가 쓴다.

  자료 추가 위치
    B 분자-생화학 탐구 → _data/molecular_explorers.yml 맨 아래에만 항목 추가 (번호 자동)
    A, C, D            → 아래 해당 <ul class="res-grid"> 맨 뒤에 <li class="res"> 추가하고
                         번호(id, .res__code)와 맨 위 "수업 고르기"의 번호 범위-개수를 고친다.

  자료 한 칸(.res)은 제목 링크 하나가 칸 전체를 덮는다. 따로 버튼 링크를 두지 않고
  .res__go 는 눈에 보이는 안내 문구일 뿐이다(스크린리더에는 번호와 제목이 한 번 읽힌다).

  heading-numbers.js 가 붙이는 1.1 / 1.2.1 번호는 이 페이지에서는 CSS 로 숨긴다.
{%- endcomment -%}

{%- assign explorer_count = site.data.molecular_explorers | size -%}
{%- assign prelearning_count = 0 -%}
{%- for item in site.data.molecular_explorers -%}
  {%- if item.prelearning -%}{%- assign prelearning_count = prelearning_count | plus: 1 -%}{%- endif -%}
{%- endfor -%}
{%- assign molecular_last = explorer_count | plus: prelearning_count -%}

<link rel="stylesheet" href="{{ '/assets/css/feedback.css' | relative_url }}">
<div class="science-portal">
  <header class="home-intro">
    <div class="home-intro__text">
      <p class="home-intro__brand">{{ site.title | escape }}</p>
      <p class="home-intro__credit">{{ site.author_credit | escape }}</p>
      <h1 id="portal-title">생명과학 수업 자료실</h1>
      <p class="home-intro__lead">
        수업에서 쓰는 시뮬레이션, 3D 분자 모형, 학습지를 모았어요.
        아래에서 수업을 골라 보세요.
      </p>
      <p class="home-intro__hint">
        프로그램을 설치하지 않아도 브라우저에서 바로 열 수 있어요.
        생물정보학 실습에서는 Google Colab을 사용해요.
      </p>
    </div>
    {% include home/population-figure.html %}
  </header>

  <nav class="home-picker" aria-labelledby="home-picker-title">
    <div class="home-picker__head">
      <p class="home-picker__title" id="home-picker-title">어느 수업 자료를 찾나요?</p>
      <p class="home-picker__help"><strong>B4</strong>처럼 수업에서 들은 번호로 찾아도 돼요.</p>
    </div>
    <ul class="home-picker__list">
      <li>
        <a class="home-picker__item course--eco" href="#ecosystem">
          <span class="home-picker__letter" aria-hidden="true">A</span>
          <span class="home-picker__course">통합과학2</span>
          <span class="home-picker__topic">생태계 - 개체군 모델링</span>
          <span class="home-picker__count"><b>A1–A3</b> 학습지&nbsp;1개, 시뮬레이션&nbsp;2개</span>
        </a>
      </li>
      <li>
        <a class="home-picker__item course--mol" href="#molecular">
          <span class="home-picker__letter" aria-hidden="true">B</span>
          <span class="home-picker__course">기초 생화학</span>
          <span class="home-picker__topic">분자 - 생화학 탐구</span>
          <span class="home-picker__count"><b>B1–B{{ molecular_last }}</b> 탐색기&nbsp;{{ explorer_count }}개{% if prelearning_count > 0 %}, 사전&nbsp;학습&nbsp;{{ prelearning_count }}개{% endif %}</span>
        </a>
      </li>
      <li>
        <a class="home-picker__item course--bio" href="#bioinformatics">
          <span class="home-picker__letter" aria-hidden="true">C</span>
          <span class="home-picker__course">생물정보학 특강</span>
          <span class="home-picker__topic">생물정보학 - 데이터</span>
          <span class="home-picker__count"><b>C1–C2</b> 5일&nbsp;강좌, 웹&nbsp;학습지&nbsp;1개</span>
        </a>
      </li>
      <li>
        <a class="home-picker__item course--gene" href="#gene-editing">
          <span class="home-picker__letter" aria-hidden="true">D</span>
          <span class="home-picker__course">생명공학기술</span>
          <span class="home-picker__topic">유전자 편집과 생물안전성</span>
          <span class="home-picker__count"><b>D1</b> | 시뮬레이션&nbsp;1개</span>
        </a>
      </li>
    </ul>
  </nav>

  <section class="feedback-home" data-feedback-home aria-labelledby="feedback-home-title">
    <div class="feedback-home__head">
      <h2 id="feedback-home-title">학생 의견 게시판</h2>
      <a class="feedback-home__link" href="{{ '/feedback/' | relative_url }}">전체 의견 보기 →</a>
    </div>
    <p class="feedback-home__help" data-feedback-intro>궁금한 점이나 고치면 좋을 점을 알려 주세요. 글을 올리면 바로 공개됩니다.</p>
    <ul class="feedback-list" data-feedback-recent aria-label="최근 학생 의견"></ul>
    <div class="feedback-home__actions">
      <button class="feedback-button feedback-button--primary" type="button" data-feedback-compose>＋ 의견 남기기</button>
    </div>
  </section>

  <div id="courses">

    <section class="course course--eco" id="ecosystem" aria-labelledby="ecosystem-module-title">
      <div class="course__head">
        <p class="course__tab"><span class="course__letter">A</span>통합과학2</p>
        <h2 id="ecosystem-module-title">생태계 - 개체군 모델링</h2>
        <p class="course__note">
          서로 다른 모형 2개로 생태계의 변화를 살펴보세요. 그래프에서 찾은 관계를 학습지에 적어 보세요.
        </p>
      </div>

      <div class="res res--lead" id="A1">
        <p class="res__kind">{% include home/icon.html name="worksheet" %}학습지 (약 20분) <span class="res__flag">여기서 시작</span></p>
        <h3 class="res__title"><span class="res__code">A1</span> <a href="{{ '/predator-prey-worksheet/' | relative_url }}">포식자와 피식자, 누가 먼저 변할까?</a></h3>
        <p class="res__desc">
          어느 개체군이 먼저 변할까요? 그래프에서 변화의 순서와 시간 지연을 읽고 그 이유를 설명해 보세요.
        </p>
        <span class="res__go" aria-hidden="true">학습지 시작하기 <span class="arrow">→</span></span>
      </div>

      <p class="course__sub">학습지에서 함께 쓰는 시뮬레이션</p>
      <ul class="res-grid">
        <li class="res" id="A2">
          <p class="res__kind">{% include home/icon.html name="graph" %}개체군 동역학 시뮬레이션</p>
          <h3 class="res__title"><span class="res__code">A2</span> <a href="{{ '/predator-prey-simulation/' | relative_url }}">포식자-피식자 동역학 실험실</a></h3>
          <p class="res__desc">
            포식자와 피식자 개체군의 크기가 시간에 따라 어떻게 달라지는지 그래프에서 비교해 보세요.
          </p>
          <span class="res__go" aria-hidden="true">시뮬레이션 열기 <span class="arrow">→</span></span>
        </li>
        <li class="res" id="A3">
          <p class="res__kind">{% include home/icon.html name="graph" %}개체 기반 시뮬레이션</p>
          <h3 class="res__title"><span class="res__code">A3</span> <a href="{{ '/predator-prey-simulation-2/' | relative_url }}">토끼와 늑대 숲 생태계</a></h3>
          <p class="res__desc">
            토끼와 늑대의 이동, 먹이, 번식 조건을 바꿔 보세요. 개체의 행동이 모이면 숲은 어떻게 달라질까요?
          </p>
          <span class="res__go" aria-hidden="true">시뮬레이션 열기 <span class="arrow">→</span></span>
        </li>
      </ul>
    </section>

    <section class="course course--mol" id="molecular" aria-labelledby="molecular-module-title">
      <div class="course__head">
        <p class="course__tab"><span class="course__letter">B</span>2026 HAFS Elective Track / Basic Biochemistry</p>
        <h2 id="molecular-module-title">분자 - 생화학 탐구</h2>
        <p class="course__note">
          분자를 돌려 보고 반응 조건도 바꿔 보세요. 분자의 구조와 화학적 성질이 다른 분자와의 상호작용에 어떤 영향을 줄까요?
        </p>
      </div>

      <ol class="res-list">
        {%- assign n = 0 %}
        {%- for item in site.data.molecular_explorers %}
        {%- comment -%} 사전 학습은 연결된 탐색기 바로 앞 칸. 번호도 그 순서대로 붙는다 {%- endcomment -%}
        {%- if item.prelearning %}
        {%- assign n = n | plus: 1 %}
        {%- assign next = n | plus: 1 %}
        <li class="res res--prep" id="B{{ n }}">
          <p class="res__kind">{% include home/icon.html name="cards" %}{{ item.prelearning.label }} (B{{ next }} 전에 해 보세요)</p>
          <h3 class="res__title"><span class="res__code">B{{ n }}</span> <a href="{{ item.prelearning.url }}">{{ item.prelearning.title }}</a></h3>
          <p class="res__desc">{{ item.prelearning.description }}</p>
          <p class="res__tags">{{ item.prelearning.meta }}</p>
          <span class="res__go" aria-hidden="true">{{ item.prelearning.cta }} <span class="arrow">→</span></span>
        </li>
        {%- endif %}
        {%- assign n = n | plus: 1 %}
        <li class="res" id="B{{ n }}">
          <p class="res__kind">{% include home/icon.html name="molecule" %}{{ item.label }}{% if item.status and item.status != "운영 중" %} <span class="res__flag">{{ item.status }}</span>{% endif %}</p>
          <h3 class="res__title"><span class="res__code">B{{ n }}</span> <a href="{{ item.url }}">{{ item.title }}</a></h3>
          <p class="res__desc">{{ item.description }}</p>
          {%- if item.meta %}
          <p class="res__tags">{{ item.meta | join: " / " }}</p>
          {%- endif %}
          <span class="res__go" aria-hidden="true">{{ item.cta }} <span class="arrow">→</span></span>
        </li>
        {%- endfor %}
      </ol>
    </section>

    <section class="course course--bio" id="bioinformatics" aria-labelledby="bioinformatics-module-title">
      <div class="course__head">
        <p class="course__tab"><span class="course__letter">C</span>2025 HSHS 생물정보학 특강</p>
        <h2 id="bioinformatics-module-title">생물정보학 - 데이터</h2>
        <p class="course__note">
          공개 데이터와 분석 도구로 생명과학의 질문에 답해 보세요.
        </p>
      </div>

      <ul class="res-grid">
        <li class="res" id="C1">
          <p class="res__kind">{% include home/icon.html name="book" %}5일 과정 강좌</p>
          <h3 class="res__title"><span class="res__code">C1</span> <a href="{{ '/bioinformatics/' | relative_url }}">생물정보학 기초</a></h3>
          <p class="res__desc">
            Biopython으로 공개 데이터를 읽고 서열, 단백질 구조, 유전 평형, 변이를 살펴보세요.
          </p>
          <p class="res__tags">Google Colab 활용, 탐구 활동 중심</p>
          <span class="res__go" aria-hidden="true">강좌 안내 보기 <span class="arrow">→</span></span>
        </li>
        <li class="res" id="C2">
          <p class="res__kind">{% include home/icon.html name="worksheet" %}웹 학습지</p>
          <h3 class="res__title"><span class="res__code">C2</span> <a href="{{ '/bioinformatics/pcr-primer-design/' | relative_url }}">PCR과 프라이머 디자인</a></h3>
          <p class="res__desc">
            PCR 산물에 대한 내 예측과 프라이머의 적합성을 판단한 근거를 학습지에 정리해 보세요.
          </p>
          <span class="res__go" aria-hidden="true">학습지 열기 <span class="arrow">→</span></span>
        </li>
      </ul>
    </section>

    <section class="course course--gene" id="gene-editing" aria-labelledby="gene-editing-module-title">
      <div class="course__head">
        <p class="course__tab"><span class="course__letter">D</span>유전자 편집과 생물안전성</p>
        <h2 id="gene-editing-module-title">유전자 편집과 생물안전성</h2>
        <p class="course__note">달라진 유전정보가 자손에게 어떻게 전달되는지 살펴보세요. LMO의 환경 위해성을 평가하려면 어떤 근거가 더 필요할까요?</p>
      </div>

      <ul class="res-grid">
        <li class="res" id="D1">
          <p class="res__kind">{% include home/icon.html name="graph" %}인터랙티브 유전 시뮬레이터</p>
          <h3 class="res__title"><span class="res__code">D1</span> <a href="{{ '/gene-drive-simulator/' | relative_url }}">유전자 드라이브는 어떻게 퍼질까?</a></h3>
          <p class="res__desc">멘델 유전과 유전자 드라이브에서 세대별 유전자형 구성이 어떻게 달라지는지 비교해 보세요.</p>
          <span class="res__go" aria-hidden="true">시뮬레이션 열기 <span class="arrow">→</span></span>
        </li>
      </ul>
    </section>

  </div>
</div>

<script type="module" src="{{ '/assets/js/feedback.js' | relative_url }}?v={{ site.github.build_revision }}"></script>
